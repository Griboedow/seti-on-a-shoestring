#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ "${1:-}" = "--archive" ]; then
    for script in download prepare masks catalogs sample; do
        python -B "$script.py"
    done
fi
for script in match recover verify; do
    python -B "$script.py"
done
