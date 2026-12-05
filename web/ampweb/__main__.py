"""Run the web app:  python -m ampweb  (settings: AMPWEB_CONFIG=/path/to/ampweb.toml)."""
import logging
import os

import uvicorn

from .config import load_settings
from .main import create_app


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(levelname)s %(message)s")
    settings = load_settings()
    host = os.environ.get("AMPWEB_HOST", "127.0.0.1")
    port = int(os.environ.get("AMPWEB_PORT", "8080"))
    # Behind our own reverse proxy (deploy/Caddyfile) trust its X-Forwarded-* headers so the
    # app sees https:// and the real client address; never trust them from anyone else.
    uvicorn.run(create_app(settings), host=host, port=port, timeout_keep_alive=75,
                proxy_headers=settings.trust_proxy, forwarded_allow_ips="127.0.0.1")


if __name__ == "__main__":
    main()
