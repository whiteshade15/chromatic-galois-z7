#!/bin/sh
# Needs python3 and cypari2 (pip install cypari2). About 3 minutes.
set -e
D=$(cd "$(dirname "$0")" && pwd)
python3 "$D/verify.py"
python3 "$D/review/blocks.py"
python3 "$D/review/small_instance.py"
python3 "$D/review/galois.py"
python3 "$D/review/assemble.py"
