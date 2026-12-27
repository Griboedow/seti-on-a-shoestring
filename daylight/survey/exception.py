"""One predeclared diagnostic on the crowded SAP-only edge trigger."""

import numpy as np
import pandas as pd
from bridge import LEFT, RIGHT, measure
from ground import query, test
from scan import HERE, grids, load

TIC = 28226575


def predicted(stars, bins):
    _, ids, _crowd, scale, x = next(g for g in grids(stars, bins) if g[0] == "blend")
    ok, sgn, h, _dep = next(measure(x, scale, 0, 1))
    assert sgn == "fade" and list(ids[ok][h[:, 0]]) == [TIC] and not h[:, 1].any()
    return pd.DataFrame(
        [{"tic": TIC, "start": 2782.25, "width": 1.25, "sign": "fade", "kind": "exception"}]
    )


def peers(stars, bins):
    field = stars[stars.sha256.notna() & (stars.ccd == stars.at[TIC, "ccd"])]
    b = bins[bins.tic.isin(field.index)].copy()
    b.quarter -= 11080
    records = []
    for days in [0, -7, -6, -5, -4, 4, 5, 6, 7]:
        lo, hi = LEFT + 4 * days, RIGHT + 4 * days
        ls = b[b.quarter.between(lo - 22, lo - 11)]
        rs = b[b.quarter.between(hi + 10, hi + 21)]
        ok = set(ls.groupby("tic").size().loc[lambda n: n >= 8].index) & set(
            rs.groupby("tic").size().loc[lambda n: n >= 8].index
        )
        a = b[b.quarter == lo - 1].set_index("tic")
        z = b[b.quarter == hi].set_index("tic")
        eligible = sorted(ok & set(a.index) & set(z.index))
        for col in ["sap", "pdc", "sky"]:
            bases = pd.concat([ls, rs]).groupby("tic")[col].median().loc[eligible]
            left = 1 - a.loc[eligible, col] / bases
            right = 1 - z.loc[eligible, col] / bases
            others = (left.drop(TIC, errors="ignore") >= 0.03) & (
                right.drop(TIC, errors="ignore") >= 0.03
            )
            records.append(
                {
                    "offset": days,
                    "channel": col,
                    "peers": len(others),
                    "low": int(others.sum()),
                    "base": bases.get(TIC, np.nan),
                    "before": left.get(TIC, np.nan),
                    "after": right.get(TIC, np.nan),
                }
            )
    return pd.DataFrame(records)


def main():
    s, b = load()
    p = predicted(s, b)
    d = peers(s, b)
    d.to_csv(HERE / "peers.csv", index=False)
    print(
        d[d.channel == "sap"].to_string(index=False),
        d[d.offset == 0].to_string(index=False),
        flush=True,
    )
    star = s.loc[TIC]
    cone, obs = query(TIC, star.ra, star.dec)
    cones = pd.DataFrame([cone])
    checks, visits = test(cones, obs, p)
    for name, frame in [
        ("cone", cones),
        ("observations", obs),
        ("checks", checks),
        ("visits", visits),
    ]:
        frame.to_csv(HERE / f"exception_{name}.csv", index=False)
    print(checks.to_string(index=False), visits[visits.offset == 0].to_string(index=False))


if __name__ == "__main__":
    main()
