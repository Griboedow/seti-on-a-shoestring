"""Run every primary test offline from a checkout and verify cross-study coverage."""

import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read_rows(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8-sig"))


def audit():
    if not __debug__:
        raise RuntimeError("Run without -O so all numerical assertions are enabled")
    for section in ("data", "voltages", "handedness", "response"):
        subprocess.run([sys.executable, "verify.py"], cwd=ROOT / section, check=True)

    # Keep the pulsars in the two analyses linked, even when individual gates differ.
    inputs = {r["name"]: r for r in read_rows("data/catalog.csv")}
    eligible = {name for name, row in inputs.items() if row["status"] == "ok"}
    hand = {r["name"]: r for r in read_rows("handedness/results.csv")}
    response = {r["name"]: r for r in read_rows("response/scores.csv")}
    gates = {r["name"]: r for r in read_rows("response/gates.csv")}
    excluded = {r["name"] for r in read_json("handedness/exposure.json")["excluded"]}
    assert eligible == set(gates)
    assert set(inputs) == set(hand) | excluded and excluded.isdisjoint(hand)
    assert set(hand) <= eligible and set(response) <= eligible
    assert {k for k, r in gates.items() if r["status"] == "eligible"} == set(response)
    for name in set(hand) & set(response):
        expected = 128 * (int(inputs[name]["rotations"]) // 128)
        assert int(hand[name]["rotations"]) == int(response[name]["used"]) == expected
    for name in ("J0835-4510", "J0953+0755"):
        assert name not in inputs
    stars = read_rows("voltages/stars.csv")
    assert len({r["star"] for r in stars}) == len(stars)
    assert len(stars) == read_json("voltages/results.json")["stars"]
    print(
        f"Cross-checked {len(hand)} Stokes targets, {len(response)} response targets and {len(stars)} Green Bank stars."
    )


if __name__ == "__main__":
    audit()
