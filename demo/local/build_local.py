#!/usr/bin/env python3
"""Assemble the offline app: ampliconflow-local/ + ampliconflow-local.zip, and a pip wheel.

    python3 build_local.py <site-dir> <jszip.min.js> <out-dir> [--wheel]
                           [--page=ampliconflow-shotgun.html --data=db,db_gtdb,db_amr,ex_shotgun --name=ampliconflow-shotgun-local]

--page / --data / --name build another app from the same site (the separate shotgun app): its page, the data
folders it loads, and the name of the ZIP and its folder.

<site-dir> is the built demo (ampliconflow-demo.html and its data folders) from ../build.py.
The page is wrapped in a full HTML document (claude.ai adds that skeleton itself).
--wheel also builds dist/ampliconflow_local-<version>-py3-none-any.whl (needs pip + setuptools):
  pip install <that wheel>  ->  command "ampliconflow".
"""
import os
import re
import shutil
import subprocess
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
site, jszip, out = args[0], args[1], args[2]
PAGE = opts.get("page", "ampliconflow-demo.html")
NAME = opts.get("name", "ampliconflow-local")
DATA = tuple(opts["data"].split(",")) if "data" in opts else ("db", "db_its", "db_gtdb", "db_unite", "db_amr", "ex2", "ex_its", "ex_shotgun")     # folders the page loads
VERSION = re.search(r'__version__ = "([^"]+)"', open(os.path.join(HERE, "app.py")).read()).group(1)


CDN_JSZIP = '<script src="https://cdnjs.cloudflare.com/ajax/libs/jszip/3.10.1/jszip.min.js"></script>'


def offline(page):
    """The offline app loads its own copy of JSZip instead of the CDN one (no network request at all)."""
    return page.replace(CDN_JSZIP, '<script src="vendor/jszip.min.js"></script>')


def fill_site(dst):
    os.makedirs(os.path.join(dst, "vendor"), exist_ok=True)
    page = offline(open(os.path.join(site, PAGE), encoding="utf-8").read())
    doc = ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
           '<meta name="viewport" content="width=device-width, initial-scale=1">\n' + page + '\n</html>\n')
    with open(os.path.join(dst, "index.html"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(doc)
    for d in DATA:
        shutil.copytree(os.path.join(site, d), os.path.join(dst, d))
    shutil.copy(jszip, os.path.join(dst, "vendor", "jszip.min.js"))


# site/kit/: lets the web app assemble this same offline ZIP in the browser ("Download the offline app")
import json
sk = os.path.join(site, "kit")
shutil.rmtree(sk, ignore_errors=True)
os.makedirs(sk)
kit_files = []
for f in ("app.py", "start_windows.bat", "start_mac_linux.sh", "requirements.txt", "README.txt"):
    src = f if f.endswith(".txt") else f + ".txt"
    shutil.copy(os.path.join(HERE, f), os.path.join(sk, src))
    kit_files.append([src, f])
_page = offline(open(os.path.join(site, PAGE), encoding="utf-8").read())
with open(os.path.join(sk, "index.html.txt"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
             '<meta name="viewport" content="width=device-width, initial-scale=1">\n' + _page + '\n</html>\n')
kit_files.append(["index.html.txt", "app/index.html"])
data_files = []
for d in DATA + ("vendor",):
    for r, _, fs in os.walk(os.path.join(site, d)):
        for f in sorted(fs):
            if d == "vendor" and f != "jszip.min.js":
                continue
            data_files.append(os.path.relpath(os.path.join(r, f), site).replace(os.sep, "/"))
json.dump({"kit": kit_files, "data": sorted(data_files)}, open(os.path.join(sk, "files.json"), "w"))
print("site kit list:", len(data_files), "data files")

kit = os.path.join(out, NAME)
shutil.rmtree(kit, ignore_errors=True)
os.makedirs(kit)
for f in ("app.py", "start_windows.bat", "start_mac_linux.sh", "requirements.txt", "README.txt"):
    shutil.copy(os.path.join(HERE, f), kit)
fill_site(os.path.join(kit, "app"))

zpath = os.path.join(out, NAME + ".zip")
with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for root, _, files in os.walk(kit):
        for f in sorted(files):
            p = os.path.join(root, f)
            info = zipfile.ZipInfo.from_file(p, os.path.relpath(p, out))
            if f.endswith((".sh", ".py")):
                info.external_attr = 0o755 << 16
            with open(p, "rb") as fh:
                z.writestr(info, fh.read(), zipfile.ZIP_DEFLATED)
print(zpath, round(os.path.getsize(zpath) / 1e6, 1), "MB")

if "--wheel" in sys.argv:
    pkg_root = os.path.join(out, "wheel-src")
    shutil.rmtree(pkg_root, ignore_errors=True)
    pkg = os.path.join(pkg_root, "ampliconflow_local")
    os.makedirs(pkg)
    shutil.copy(os.path.join(HERE, "app.py"), pkg)
    open(os.path.join(pkg, "__init__.py"), "w").write('"""AmpliconFlow local app."""\nfrom .app import __version__, main  # noqa: F401\n')
    open(os.path.join(pkg, "__main__.py"), "w").write("from .app import main\n\nmain()\n")
    fill_site(os.path.join(pkg, "site"))
    shutil.copy(os.path.join(HERE, "README.txt"), pkg_root)
    open(os.path.join(pkg_root, "pyproject.toml"), "w").write(f'''[build-system]
requires = ["setuptools>=64"]
build-backend = "setuptools.build_meta"

[project]
name = "ampliconflow-local"
version = "{VERSION}"
description = "AmpliconFlow: 16S/ITS amplicon and shotgun metagenome analysis in your browser, on your own computer"
readme = {{file = "README.txt", content-type = "text/plain"}}
requires-python = ">=3.8"
license = {{text = "MIT"}}
authors = [{{name = "Afribiolink Academy", email = "contact@afribiolinks.com"}}]
classifiers = ["Programming Language :: Python :: 3", "Topic :: Scientific/Engineering :: Bio-Informatics"]

[project.urls]
Homepage = "https://afribiolinks.com"

[project.scripts]
ampliconflow = "ampliconflow_local.app:main"

[tool.setuptools]
packages = ["ampliconflow_local"]
include-package-data = true

[tool.setuptools.package-data]
ampliconflow_local = ["site/*", "site/*/*", "site/*/*/*"]
''')
    dist = os.path.join(out, "dist")
    subprocess.run([sys.executable, "-m", "pip", "wheel", "--no-deps", "-q", "-w", dist, pkg_root], check=True)
    for f in os.listdir(dist):
        print(os.path.join(dist, f), round(os.path.getsize(os.path.join(dist, f)) / 1e6, 1), "MB")
