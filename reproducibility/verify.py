"""Audit the archived analysis inputs offline with Python's standard library.

Run python reproducibility/verify.py at the root of a full checkout.
"""

import hashlib
import json
import os
from pathlib import Path

if __package__:
    from .frozen_inputs import REVISIONS, ROOT, locked_sha256, manifest_digest
else:
    from frozen_inputs import REVISIONS, ROOT, locked_sha256, manifest_digest


def expect(condition, name):
    if not condition:
        raise ValueError(f"Mismatch for {name}")


def check_pairs():
    for name, (current, archived) in REVISIONS.items():
        p = ROOT / name
        contents = p.read_bytes().replace(b"\r\n", b"\n")
        expect(hashlib.sha256(contents).hexdigest() == current, name)
        expect(current != archived and locked_sha256(p) == archived, name)
        # One extra byte or a different location must not inherit the identity.
        damaged = hashlib.sha256(contents + b" ").hexdigest()
        expect(manifest_digest(p, damaged) == damaged, name)
        expect(manifest_digest(p.with_suffix(".other"), current) == current, name)
        expect(manifest_digest(p, archived) == archived, name)


def inputs():
    # Each record carries the path, its original digest and the table convention.
    for study in ("relay", "passage", "hydroxyl", "eight", "southern"):
        base = ROOT / study
        files = (
            ["early.json", "late.json"]
            if study in ("eight", "southern")
            else ["lock.json"]
        )
        for filename in files:
            meta = json.loads((base / filename).read_bytes())
            for key, expected in meta["inputs"].items():
                yield base / key, expected, False
            for key, name in (
                ("predictions", "predictions.csv"),
                ("selection", "early.csv"),
                ("forecast", "forecast.csv"),
                ("manifest", "early_files.csv"),
            ):
                if key in meta:
                    yield base / name, meta[key], False
            if "cache" in meta:
                raw = json.dumps(meta["inputs"], sort_keys=True).encode()
                expect(
                    hashlib.sha256(raw).hexdigest().startswith(meta["cache"]),
                    base / filename,
                )

    studies = {
        "glint", "teeth", "seismic", "pilots", "midpoint", "footprints", "crossings", "reversal", "beyond", "ceilings", "difference", "parallax", "oneside", "groundbeam", "chaos", "chaos/blind_radio", "chaos/extension",
        "chaos/intervals", "chaos/moments", "chaos/moment_match", "chaos/skewness",
        "chaos/grammar_optical", "chaos/grammar_radio", "chaos/grammar_visits",
        "chaos/joint_optical", "chaos/joint_radio", "chaos/joint_visits",
        "chaos/phase_window", "chaos/return_epochs", "chaos/return_optical",
        "chaos/return_phase", "chaos/return_radio", "chaos/return_visits",
    }
    # Include new timing studies without having to edit this list on every run.
    # Keep the original set mandatory so that missing directories still fail.
    for folder, children, files in os.walk(ROOT / "chaos"):
        children[:] = [name for name in children if name not in ("scratch", "__pycache__")]
        if any(name.endswith("lock.json") for name in files):
            studies.add(Path(folder).relative_to(ROOT).as_posix())
    for study in sorted(studies):
        base = ROOT / study
        manifests = sorted(base.glob("*lock.json"))
        expect(bool(manifests), study)
        for path in manifests:
            state = json.loads(path.read_bytes())
            hashes = state.get("hashes", state.get("sha256", state))
            if study == "chaos/hand_reference" and path.name == "acquire_lock.json":
                # Only files are repository paths. The data section fingerprints
                # decoded arrays inside the optional Arecibo voltage cache.
                expect(set(state) == {"files", "data"} and len(state["data"]) == 16, path)
                hashes = state["files"]
            expect(isinstance(hashes, dict) and hashes, path)
            for name, digest in hashes.items():
                yield base / name, digest, False

    base = ROOT / "facets"
    manifest = json.loads((base / "lock.json").read_bytes())
    for section in ("inputs", "outputs"):
        for name, digest in manifest[section].items():
            yield base / name, digest, False

    base = ROOT / "lowmass"
    manifest = json.loads((base / "continuum_lock.json").read_bytes())
    for name, kind in (("continuum_fit.csv", "fit"), ("continuum.py", "script"),
                       ("continuum_plan.md", "plan")):
        yield base / name, manifest[kind + "_sha256"], False

    scores = ROOT / "nodes/test/scores.json"
    d = json.loads(scores.read_bytes())
    for name, value in d["results"].items():
        yield scores.parent / name, value, False
    for name, value in d.items():
        if name not in ("threshold", "results"):
            yield ROOT / name, value, False

    base = ROOT / "doppler"
    for folder, count in (("results", 13), ("refined", 3)):
        early = sorted((base / folder).glob("*_early.json"))
        expect(len(early) == count, folder)
        for previous in early:
            for path in (
                previous,
                previous.with_name(previous.name.replace("_early.json", "_late.json")),
            ):
                meta = json.loads(path.read_bytes())
                for name, expected in meta.get(
                    "inputs", meta.get("input_hashes")
                ).items():
                    yield base / name, expected, True
                yield (
                    previous.with_suffix(".csv"),
                    meta.get("early", meta.get("early_csv")),
                    True,
                )


def main():
    check_pairs()
    seen = set()
    count = 0
    for path, expected, crlf in inputs():
        key = path.resolve().relative_to(ROOT).as_posix()
        if path.suffix in (".gz", ".npz"):
            actual = hashlib.sha256(path.read_bytes()).hexdigest()
        else:
            actual = locked_sha256(path, csv_crlf=crlf)
        expect(actual == expected, key)
        if key in REVISIONS:
            expect(expected == REVISIONS[key][1], key)
            seen.add(key)
        count += 1
    expect(seen == set(REVISIONS), "revision coverage")
    print(f"Verified {count} recorded digests and {len(seen)} exact revision pairs.")


if __name__ == "__main__":
    main()
