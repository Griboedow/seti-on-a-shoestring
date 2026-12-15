"""Paired harmonic reference, source-clock comparison and exact conditional sensitivity."""
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from extract import extract, metadata


HERE = Path(__file__).resolve().parent
MIN_PACKETS = 32


def pin(create=False):
    keys = ["protocol.md", "extract.py", "study.py", "../xray_pulses/selection.csv",
            "../spin_harmonics/moments.npz", "../spin_harmonics/visits.csv"]
    keys += ["../xray_pulses/"+s+"_"+f for s in "ABCD"
             for f in ("manifest.csv", "blocks.csv", "pulses.npz")]
    digests = {}
    for key in keys:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n", b"\n")
        digests[key] = hashlib.sha256(b).hexdigest()
    path = HERE/"plan.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(digests, sort_keys=True, indent=2)+"\n").encode())
    if digests != json.loads(path.read_text()):
        raise ValueError("A locked input changed")


def inputs():
    with np.load(HERE/"packets.npz", allow_pickle=False) as archive:
        for row in metadata():
            obsid = row["obsid"]
            yield {k: row[k] for k in ("name", "stage", "obsid")}, {
                prefix: archive[obsid+"_"+prefix] for prefix in ("q", "p", "clock", "nq", "np", "block", "tick")}


def coverage(a):
    keep = (a["nq"] > 0) & (a["np"] > 0)
    z = {}
    out = dict(scheduled=len(keep))
    for k in ("q", "p", "clock"):
        v = a[k]
        n = a["nq" if k == "q" else "np"]
        valid = (n > 0) & (abs(v) > 0)
        keep &= valid
        z[k] = np.sqrt(2/np.maximum(n, 1))*abs(v)
        both = valid.all(axis=1)
        co = np.cos(np.angle(v[:, 0]*v[:, 1].conj()))
        out[k+"_median"] = float(np.median(z[k][valid]))
        out[k+"_agree"] = float(np.mean(co[both]))
        out[k+"_strong"] = int((z[k] >= 3).all(axis=(1, 2)).sum())
    structural = keep.all(axis=(1, 2))
    strong = structural & (np.minimum.reduce(list(z.values())) >= 3).all(axis=(1, 2))
    out.update(complete=int(structural.sum()), matched_strong=int(strong.sum()))
    return out, {"all": structural, "strong": strong}


def groups(block, good):
    runs = [np.flatnonzero(good & (block == b)) for b in np.unique(block)]
    keep = [r for r in runs if len(r) >= 2]
    selected = np.concatenate(keep) if keep else np.array([], dtype=int)
    swap = np.concatenate([np.roll(r, -1) for r in keep]) if keep else selected.copy()
    return selected, swap


def angles(a):
    r = np.angle(a["q"]) @ np.array([2, -3, 1])
    third = np.angle(a["p"]) @ np.array([1, -2, 1])
    clock = np.angle(a["clock"]) @ np.array([3, -6, 3])
    return r, {"third": third, "clock": clock}


def gates(s):
    c2 = np.cos(2*s).mean(axis=0).min()
    c4 = abs(np.cos(4*s).mean(axis=0)).max()
    bit = np.sin(s) >= 0
    share = bit.mean(axis=0)
    minority = np.minimum(share, 1-share).min()
    agreement = (bit[:, 0] == bit[:, 1]).mean()
    ok = c2 >= .40 and c4 <= .35 and agreement >= .80 and minority >= .20
    return dict(cos2=c2, cos4=c4, minority=minority, agreement=agreement, signs=int(ok))


def performance(s, delta, scheduled):
    sign = np.array([1, -1])[:, None, None]
    y = s[None]+4*sign*delta
    correct = (np.sin(y) >= 0) == (sign > 0)
    arms = correct.mean(axis=(0, 1))
    joint = correct.all(axis=2)
    return dict(arm0=arms[0], arm1=arms[1], joint=joint.mean(), per_scheduled=joint.sum()/(2*scheduled))


def summarize():
    exposures, sky, sensitivity = [], [], []
    for row, a in inputs():
        info, panels = coverage(a)
        r, controls = angles(a)
        for panel, good in panels.items():
            idx, swap = groups(a["block"], good)
            ready = len(idx) >= MIN_PACKETS
            base = dict(**row, panel=panel, used=len(idx))
            exposures.append(dict(**base, **info, supported=int(ready),
                                  q_photons=int(a["nq"][idx].sum()),
                                  reference_photons=int(a["np"][idx].sum())))
            if not ready:
                continue
            contrasts = {}
            rows = {}
            for key, h in controls.items():
                s = contrasts[key] = r[idx]-h[idx]
                other = r[idx]-h[swap]
                cos = np.cos(s).mean(axis=0)
                lag = np.cos(other).mean(axis=0)
                gain = (cos-lag).min()
                rows[key] = dict(**base, reference=key, cos_arm0=cos[0], cos_arm1=cos[1],
                                 shifted_arm0=lag[0], shifted_arm1=lag[1], gain=gain,
                                 timing=int(gain >= .10), **gates(s), shifted_signs=gates(other)["signs"])
            real = rows["third"]
            for key, values in rows.items():
                candidate = real["signs"] and real["timing"] and not (
                    real["shifted_signs"] or rows["clock"]["signs"])
                sky.append(dict(**values, candidate=int(candidate) if key == "third" else ""))
            contrasts["exact_reference"] = r[idx]
            for denom in (32, 16):
                scores = {k: performance(s, np.pi/denom, len(r)) for k, s in contrasts.items()}
                gain = scores["third"]["joint"]-scores["clock"]["joint"]
                for key, values in scores.items():
                    main = key == "third"
                    sensitivity.append(dict(**base, reference=key, kick_deg=180/denom, **values,
                                            gain=gain if main else "",
                                            useful=int(values["joint"] >= .90 and gain >= .08) if main else ""))
    return exposures, sky, sensitivity


def reproduce(create=False):
    pin()
    for name, rows in zip(("exposure", "sky", "sensitivity"), summarize()):
        path = HERE/(name+".csv")
        rows = [{k: f"{v:.10f}" if isinstance(v, (np.floating, float)) else str(v)
                 for k, v in row.items()} for row in rows]
        if create and not path.exists():
            with path.open("x", encoding="utf-8", newline="") as out:
                w = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
        with path.open(encoding="utf-8", newline="") as file:
            assert list(csv.DictReader(file)) == rows, name
    print("Exposure, timing controls, sign tests and conditional sensitivity reproduced.")


if __name__ == "__main__":
    pin("--lock" in sys.argv)
    if "--lock" not in sys.argv:
        if "--extract" in sys.argv:
            extract(create=True)
        reproduce("--create" in sys.argv)
