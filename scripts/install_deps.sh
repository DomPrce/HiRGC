#!/usr/bin/env bash
# Install all dependencies required to build, test, and benchmark HiRGC.
# Authors: Dominik Prce, Ivan Cosic
set -euo pipefail

if [[ "$(uname -s)" != "Linux" ]]; then
  echo "warning: this script targets Debian/Ubuntu Linux; on other systems install equivalents manually" >&2
fi

if command -v apt-get >/dev/null 2>&1; then
  sudo apt-get update
  sudo apt-get install -y \
    build-essential \
    cmake \
    git \
    p7zip-full \
    python3 \
    python3-pip \
    python3-venv \
    curl \
    wget
fi

python3 -m pip install --user --upgrade pip
python3 -m pip install --user matplotlib pandas numpy

echo "Dependencies installed."
