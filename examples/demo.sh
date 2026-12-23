#!/bin/sh
# Build, run the default scene, validate against embedded truth,
# and regenerate the preview image from the real CSV output.
set -e
cd "$(dirname "$0")/.."
make -s radar-doppler
./radar-doppler demo
./radar-doppler validate
python3 tools/make_preview.py
