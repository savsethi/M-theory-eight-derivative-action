#!/bin/sh
set -eu
for name in waves check_cubic_phase normalization bottom saturation; do
    python3 -B "supplement/$name.py"
done
