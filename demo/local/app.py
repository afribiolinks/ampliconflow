#!/usr/bin/env python3
"""AmpliconFlow on your own computer.

Starts a small web server on this computer only (127.0.0.1) and opens the
analysis page in your browser. Your FASTQ files are read by the browser and never
leave the computer; nothing is uploaded anywhere. No internet connection is
needed once this folder is on your computer.

Uses only the Python standard library (Python 3.8 or newer): there is nothing to
install with pip.

    python app.py                 start and open the browser
    python app.py --port 9000     use another port
    python app.py --no-browser    start without opening a browser

Installed with pip (pip install ampliconflow-local), the same program starts with:  ampliconflow

Stop it with Ctrl+C (or close the window).
"""
import argparse
import functools
import http.server
import os
import socket
import sys
import threading
import re
import urllib.error
import urllib.parse
import urllib.request
import webbrowser

__version__ = "0.9.0"
HERE = os.path.dirname(os.path.abspath(__file__))
# the page and its data: "app" next to this file (ZIP download) or "site" inside the installed package
SITE = next((d for d in (os.path.join(HERE, "app"), os.path.join(HERE, "site")) if os.path.isfile(os.path.join(d, "index.html"))), os.path.join(HERE, "app"))

TYPES = {
    ".html": "text/html; charset=utf-8",
    ".js": "text/javascript; charset=utf-8",
    ".css": "text/css; charset=utf-8",
    ".json": "application/json; charset=utf-8",
    ".txt": "text/plain; charset=utf-8",
    ".png": "image/png",
    ".svg": "image/svg+xml",
}


# Public data from ENA (which mirrors NCBI SRA): the page asks the European Nucleotide Archive directly; when a
# browser refuses that (cross-origin rules), it asks this app instead, which relays the request. Only these two
# ENA hosts are relayed, only GET, and nothing is stored.
ENA_RELAY = re.compile(r"^https://(www\.ebi\.ac\.uk/ena/portal/api/|ftp\.sra\.ebi\.ac\.uk/vol1/)[A-Za-z0-9._~/?&=,;:%+-]*$")


class Handler(http.server.SimpleHTTPRequestHandler):
    extensions_map = dict(http.server.SimpleHTTPRequestHandler.extensions_map, **TYPES)

    def do_GET(self):
        path = self.path.split("#", 1)[0]
        if path == "/ena-relay-check":
            body = b"ok"
            self.send_response(200); self.send_header("Content-Type", "text/plain"); self.send_header("Content-Length", str(len(body))); self.end_headers(); self.wfile.write(body)
            return
        if path.startswith("/ena?url="):
            url = urllib.parse.unquote(path[len("/ena?url="):])
            if not ENA_RELAY.match(url):
                self.send_error(403, "Only ENA addresses are relayed")
                return
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "AmpliconFlow/" + __version__})
                with urllib.request.urlopen(req, timeout=60) as up:
                    self.send_response(up.status)
                    for h in ("Content-Type", "Content-Length"):
                        if up.headers.get(h):
                            self.send_header(h, up.headers[h])
                    self.end_headers()
                    while True:
                        chunk = up.read(1 << 16)
                        if not chunk:
                            break
                        self.wfile.write(chunk)
            except urllib.error.HTTPError as e:
                self.send_error(e.code, "ENA answered " + str(e.code))
            except (OSError, ValueError) as e:
                try:
                    self.send_error(502, "Could not reach ENA: " + str(e)[:200])
                except OSError:
                    pass
            return
        super().do_GET()

    def end_headers(self):
        self.send_header("Cache-Control", "no-cache")
        self.send_header("X-Content-Type-Options", "nosniff")
        super().end_headers()

    def log_message(self, fmt, *args):  # keep the window quiet
        pass


def free_port(preferred):
    for port in [preferred] + list(range(preferred + 1, preferred + 50)):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            try:
                s.bind(("127.0.0.1", port))
                return port
            except OSError:
                continue
    raise SystemExit("No free port found near %d; try: python app.py --port 9000" % preferred)


def main():
    if sys.version_info < (3, 8):
        raise SystemExit("Python 3.8 or newer is needed (this is %s)." % sys.version.split()[0])
    ap = argparse.ArgumentParser(description="AmpliconFlow on your own computer")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-browser", action="store_true")
    ap.add_argument("--version", action="version", version="AmpliconFlow " + __version__)
    args = ap.parse_args()
    if not os.path.isfile(os.path.join(SITE, "index.html")):
        raise SystemExit("The 'app' folder is missing next to app.py. Unzip the whole download and run app.py from inside it.")
    print("AmpliconFlow " + __version__)

    port = free_port(args.port)
    server = http.server.ThreadingHTTPServer(("127.0.0.1", port), functools.partial(Handler, directory=SITE))
    url = "http://127.0.0.1:%d/" % port
    print("AmpliconFlow is running at %s" % url)
    print("Your files stay on this computer. Keep this window open while you work; press Ctrl+C to stop.")
    if not args.no_browser:
        threading.Timer(1.0, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
