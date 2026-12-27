"""Translate estimated CCD loss into illustrative TESS signal and duration."""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def summary(w):
    s = pd.read_csv(w / "scores.csv")
    r = pd.read_csv(w / "ranked.csv")
    if (w / "detector.csv").exists():
        r = r.merge(pd.read_csv(w / "detector.csv")[["source_id", "floor"]])
    else:
        r["floor"] = np.nan
    rows = []
    for a in r.itertuples():
        p = s[s.source_id.eq(a.source_id) & s.status.eq("usable")]
        matched = p[p["shift"] == 0]
        controls = p[p["shift"] != 0]
        item = {
            "source_id": a.source_id,
            "kind": a.kind,
            "covered": len(matched),
            "controls": len(controls),
        }
        if not matched.empty:
            m = matched.iloc[0]
            tests = ["score", "sky_score"]
            gain = np.array([m[k + "1800"] - m[k] for k in tests])
            initial = m[tests].to_numpy(dtype=float)
            needed = max(0.0, max((5 - initial) / gain)) if min(gain) > 0 else np.nan
            floor_fraction = 30 / 1800 * max(a.floor, 0.0) / a.g_loss
            added = min(gain * floor_fraction)
            item.update(
                min_score=min(initial),
                two_reductions=m["pass"],
                field_hits=m.field_hits,
                centroid=m.offset,
                usable_controls=len(controls) == 2,
                control_hits=controls["pass"].sum(),
                centered=m.profile,
                passes_images=bool(m.profile and len(controls) == 2 and not controls["pass"].any()),
                full_gain=min(gain),
                seconds_needed=1800 * needed,
                ccd_30s_gain=added,
            )
        rows.append(item)
    q = pd.DataFrame(rows)
    q.to_csv(w / "duration.csv", index=False, float_format="%.10g")
    print(w.name, q.to_string(index=False), sep="\n")
    if "pass" in s:
        for i in [True, False]:
            a = s[(s["shift"] == 0) == i]
            g = a[a.status == "usable"]
            print(
                "event" if i else "shift",
                len(g),
                "usable",
                g["pass"].sum(),
                "passes",
                [
                    int((g["pass" + str(k)] & ~g["pass"].eq(True)).sum())
                    for k in [30, 40, 300, 1800]
                ],
                "new hits",
            )


if __name__ == "__main__":
    for w in [ROOT, ROOT.parent / "january", ROOT.parent / "gaia"]:
        if (w / "scores.csv").exists():
            summary(w)
