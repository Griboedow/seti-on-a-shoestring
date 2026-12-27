#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
if [ "${1:-}" = "--archive" ]; then
    for script in retrieve extract missing; do
        python -B "$script.py"
    done
    set -- --pixels
fi
python -B analyze.py
python -B summary.py
python -B verify.py "$@"
