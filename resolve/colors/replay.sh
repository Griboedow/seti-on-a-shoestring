#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
if [ "${1:-}" = "--archive" ]; then
    for script in field download pixels stamp flags; do
        python -B "$script.py"
    done
fi
for script in compare audit spikes verify; do
    python -B "$script.py"
done
