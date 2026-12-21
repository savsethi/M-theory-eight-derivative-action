#!/bin/sh
set -eu
cd "$(dirname "$0")"
for name in waves check_cubic_phase normalization bottom saturation; do
    python3 -B "analytic/$name.py"
done
