#!/bin/sh
# One-click verification on Linux and macOS.  Arguments are passed to reproduce.py, e.g.  sh scripts/reproduce.sh --group all
set -e
cd "$(dirname "$0")/.."
PY="${PYTHON:-python3.12}"
[ -d work/venv ] || { "$PY" -m venv work/venv && work/venv/bin/python -m pip install -q -r scripts/requirements.lock; }
exec work/venv/bin/python scripts/reproduce.py "$@"
