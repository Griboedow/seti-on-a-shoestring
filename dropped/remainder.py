"""Finish the existing eight forecasts, leaving the previous six outcomes intact."""

import pandas as pd

from acquire import ROOT
from decisions import later_score, predict
from resume import restore
from scan import reduce_files
from windows import examine


def run():
    early = predict(pd.read_csv(ROOT / "early_events.csv"))
    assert early.to_csv(index=False, float_format="%.13g") == (ROOT / "forecast.csv").read_text()
    table = pd.read_csv(ROOT / "windows.csv")
    assert len(early) == len(table) == 8 and (early.test == "outside").all()
    missing = set(table.loc[table.files == 0, "kepid"])
    files = pd.read_csv(ROOT / "remainder_files.csv")
    assert missing == set(files.kepid) == {9166862, 9643874}
    assert sorted(zip(files.kepid, files.quarter)) == [
        (k, q) for k in sorted(missing) for q in range(10, 18)
    ]
    assert files.status.eq("ok").all() and files.mag.between(12.5, 16.5).all()
    restore(files)
    _, events, _ = reduce_files(files, "remainder")
    hosts = pd.read_csv(ROOT / "hosts.csv").set_index("kepid", drop=False)
    new = []
    for r in early[early.kepid.isin(missing)].itertuples():
        host = hosts.loc[r.kepid]
        row = examine(r, host, files, events)
        outside = events[(events.kepid == r.kepid) & (events.test == "outside")
                         & (events.channel != r.channel) & (events.match == 1)]
        score, rank = later_score(r.phase, host.koi_period, outside)
        adjusted = min(1., rank * len(early))
        assert (score > 0) == (row["distinct"] >= 2)
        row.update(test=r.test, second=score, rank=rank, adjusted=adjusted,
                   image_repeat=score > 0, needs_raw=score > 0 and adjusted <= .025,
                   ten_adjusted=min(1., rank * 10))
        new.append(row)

    full = pd.concat([table[~table.kepid.isin(missing)], pd.DataFrame(new)])
    full = full.set_index("kepid").loc[early.kepid].reset_index()
    assert full.kepid.is_unique and len(full) == 8
    full.to_csv(ROOT / "all_eight.csv", index=False, float_format="%.13g")
    columns = ["quarters", "outside", "window", "cycles", "matches", "any_phase",
               "clean", "partial_005", "partial_020", "partial_100", "particle_005",
               "complete_020"]
    print(full[["target"] + columns].to_string(index=False))
    print(full[columns].sum())
    if full.needs_raw.any():
        print("A repeat requires raw-count checks before interpretation.")


if __name__ == "__main__":
    run()
