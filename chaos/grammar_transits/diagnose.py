"""Apply unchanged legacy memory tables after masking predicted eclipse windows."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"grammar_optical"
CAT = HERE.parents[1]/"facets/mask.csv"
sys.path.insert(0, str(OLD))
from model import Exposure, apply, BLOCK
from records import bank, original, panel, read_visit

CASES = {"full": (), "primary": (0.,), **{f"shift{i}": (i/10,) for i in range(1, 10)},
         "eclipses": (0., .5), "quarters": (.25, .75)}


def selection():
    targets = pd.read_csv(OLD/"old_B_controls.csv")
    assert len(targets) == targets.TICID.nunique() == 26 and targets.track.eq("memory").all()
    for stage in ("A", "B"):
        d = pd.read_csv(OLD/f"old_{stage}.csv")
        ids = set(d.loc[d.track.eq("memory") & d.passed, "TICID"])
        both = ids if stage == "A" else both & ids
    assert both == set(targets.TICID)
    cat = pd.read_csv(CAT)
    cat = cat[cat.tic.isin(targets.TICID)]
    valid = np.isfinite(cat[["pl_tranmid", "pl_orbper", "pl_trandur"]]).all(axis=1)
    return targets, cat[valid & (cat.pl_orbper > 0) & (cat.pl_trandur > 0)]


def btjd(r, visit):
    cad, time, *_ = original(r)
    idx = np.searchsorted(cad, visit.cad+cad[0])
    assert np.array_equal(cad[idx]-cad[0], visit.cad)
    t = time[idx]
    np.testing.assert_allclose((t-t[0])*720+.5, visit.t, rtol=0, atol=1e-8)
    return t


def kept(t, planets, shifts):
    good = np.ones(len(t), dtype=bool)
    for p in planets:
        phase = (t-(p.pl_tranmid-2457000.))/p.pl_orbper
        for offset in shifts:
            good &= np.abs((phase-offset+.5) % 1-.5)*p.pl_orbper > .8*p.pl_trandur/24+1/720
    return good


def intact(cad, mode):
    span = BLOCK*mode
    start = np.flatnonzero(cad % span == 0)
    start = start[start+span <= len(cad)]
    return int(np.count_nonzero(cad[start+span-1]-cad[start] == span-1))


def summarize(targets, cat, scores):
    results = []
    b = scores[scores.stage == "B"]
    for row in targets.itertuples():
        tic = row.TICID
        names = "; ".join(cat.loc[cat.tic == tic, "pl_name"])
        rec = dict(TICID=tic, clear=row.clear, sector=row.sector, planets=names)
        if names:
            d = b[b.TICID == tic].set_index("case")
            shifts = d[d.index.str.startswith("shift")]
            state = d.at["primary", "state"]
            wins = int(shifts.passed.sum())
            rec.update(full=d.at["full", "margin"], primary=d.at["primary", "margin"],
                       state=state, kept=int(d.at["primary", "chunks"]),
                       original=int(d.at["full", "chunks"]), shift_wins=wins,
                       shift_usable=int(shifts.status.eq("usable").sum()),
                       median_shift=shifts.margin.median(), selective=state == "margin" and wins >= 5,
                       eclipses=d.at["eclipses", "state"], quarters=d.at["quarters", "state"])
        else:
            rec.update(state="no_ephemeris")
        results.append(rec)
    return pd.DataFrame(results)


def main():
    targets, cat = selection()
    # Optional catalogue audit. The original, unfiltered response is a cache
    # outside the published inputs and never changes the analysis population.
    raw = CAT.parent/"scratch/all.csv"
    if raw.is_file():
        meta = json.loads((CAT.parent/"mask_source.json").read_text())
        assert hashlib.sha256(raw.read_bytes()).hexdigest() == meta["sha256"]
        tic = pd.read_csv(raw).tic_id.str.extract(r"(\d+)", expand=False).astype("Int64")
        assert set(tic[tic.isin(targets.TICID)]) == set(cat.tic)
    saved = bank("old")
    rows = []
    for stage in ("A", "B"):
        visits = {int(r["TICID"]): r for r in panel("old", stage)}
        for tic, group in cat.groupby("tic"):
            r = visits[tic]
            v = read_visit(r)
            t = btjd(r, v)
            planets = list(group.itertuples())
            cfg = saved[str(tic)]["memory"]
            assert cfg["mode"] > 0  # all matches use the original fixed grids
            for case, shifts in CASES.items():
                good = kept(t, planets, shifts)
                view = Exposure(v.cad[good], v.t[good], v.values[:, good], v.crowd)
                chunks = intact(view.cad, cfg["mode"])
                score, _ = apply(view, cfg)
                assert chunks == score.pop("chunks", chunks)
                assert (chunks >= 8) == (score["status"] == "usable")
                state = ("coverage" if chunks < 8 else "clock" if not score["agrees"] else
                         "pass" if score["passed"] else "margin")
                rows.append(dict(TICID=tic, sector=r["sector"], stage=stage, mode=cfg["mode"],
                                 case=case, samples=len(t), removed=int((~good).sum()),
                                 chunks=chunks, state=state, **score))
    scores = pd.DataFrame(rows)
    summary = summarize(targets, cat, scores)
    for name, data in [("visits", scores), ("targets", summary)]:
        data.to_csv(HERE/(name+".csv"), index=False, lineterminator="\n", float_format="%.13g")
    print(summary[summary.planets != ""].to_string(index=False))
    print(summary.groupby(["state", "clear"]).size())


if __name__ == "__main__":
    main()
