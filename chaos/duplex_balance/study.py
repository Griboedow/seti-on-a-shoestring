"""Reproduce the Figure 4 comparison directly from the pinned manuscript."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
import json
from lock import HERE, implementation
from extract import extract
from balance import TIME, fixed, delay, timing, synthetic


def clean(v):
    if isinstance(v, dict):
        return {k: clean(x) for k, x in v.items()}
    if isinstance(v, list):
        return [clean(x) for x in v]
    if isinstance(v, float):
        return round(float(v), 10)
    return v


def compare(current, saved, path):
    if type(current) != type(saved):
        raise ValueError(f"{path} type mismatch")
    if isinstance(current, dict):
        if current.keys() != saved.keys():
            raise ValueError(f"{path} keys differ")
        for key in current:
            compare(current[key], saved[key], path + "/" + key)
    elif isinstance(current, list):
        for i, (a, b) in enumerate(zip(current, saved, strict=True)):
            compare(a, b, path + "/" + str(i))
    elif isinstance(current, float):
        if abs(current-saved) > 2e-8:
            raise ValueError(f"{path} number mismatch")
    elif current != saved:
        raise ValueError(f"{path} differs")


def save(name, value, create):
    out = HERE / (name + ".json")
    now = clean(value)
    if create and not out.exists():
        out.write_bytes((json.dumps(now, indent=2, sort_keys=True, allow_nan=False)+"\n").encode())
    compare(now, json.loads(out.read_text()), name)


def run(create=False, fetch=False):
    implementation()
    traces, report = extract(fetch)
    save("extraction", report, create)
    measurements = dict(primary=fixed(traces), earlier=fixed(traces, TIME-.1),
                        later=fixed(traces, TIME+.1), nearest=fixed(traces, nearest=True),
                        synthetic=fixed_synthetic(traces, report, False),
                        quantized=fixed_synthetic(traces, report, True),
                        timing={k: timing(traces[k]) for k in ("A", "B")})
    save("measurements", measurements, create)
    save("sensitivity", delay(traces), create)
    return traces, measurements


def fixed_synthetic(traces, report, quantized):
    return synthetic(traces, report["axes"], quantized)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Read the manuscript online if absent.")
    parser.add_argument("--create", action="store_true", help="Write missing summaries without overwriting.")
    args = parser.parse_args()
    _, results = run(args.create, args.fetch)
    print(json.dumps(results["primary"], indent=2))
