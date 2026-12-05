#!/usr/bin/env bash
# AmpliconFlow: run   bash start_mac_linux.sh   (or double-click on a Mac after: chmod +x start_mac_linux.sh)
cd "$(dirname "$0")" || exit 1
if command -v python3 >/dev/null 2>&1; then
    exec python3 app.py "$@"
elif command -v python >/dev/null 2>&1; then
    exec python app.py "$@"
else
    echo "Python 3 was not found. Install it from https://www.python.org/downloads/ and try again."
    exit 1
fi
