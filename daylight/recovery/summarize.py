"""Count trial recovery, retaining every unavailable timestamp in denominators."""

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
K = ["source_id", "shift"]


def run():
    trials = pd.read_csv(ROOT / "trials.csv.gz")
    coverage = pd.read_csv(ROOT / "coverage.csv")
    availability = coverage.pivot(index=K, columns="hours", values="status").eq("usable")
    shared = availability.all(axis=1)
    original = trials.loc[trials.days == 0, K + ["hours", "hit"]].rename(columns={"hit": "already"})
    z = trials.merge(original, on=K + ["hours"], validate="m:1")
    z["new"] = z.hit & ~z.already
    table = []
    for (days, phase, scale, hours), q in z.groupby(["days", "phase", "scale", "hours"]):
        r = q.set_index(K).sort_index()
        assert len(r) == 92 and r.index.equals(availability.index)
        new = r["new"]
        common = new & shared
        table.append(
            {
                "days": days,
                "phase": phase,
                "scale": scale,
                "hours": hours,
                "trials": len(r),
                "usable": availability[hours].sum(),
                "fit": r.fit.sum(),
                "hits": r.hit.sum(),
                "new": new.sum(),
                "stars": new[new].index.get_level_values(0).nunique(),
                "shared": shared.sum(),
                "shared_new": common.sum(),
                "shared_stars": common[common].index.get_level_values(0).nunique(),
            }
        )
    summary = pd.DataFrame(table)
    summary.to_csv(ROOT / "counts.csv", index=False)
    print("Previously unmodified exposures")
    print(summary[summary.days == 0].to_string(index=False))
    print("New / 92 and paired on common coverage")
    print(
        summary[summary.days != 0].pivot(
            index=["scale", "days", "phase"], columns="hours", values=["new", "shared_new", "stars"]
        )
    )
    print("Control coverage")
    print(pd.crosstab(coverage.hours, coverage.status))
    roll = z[z.days > 0].pivot(index=K + ["days", "phase", "scale"], columns="hours", values="new")
    q = roll.join(shared.rename("shared"), on=K)
    print("Shared six-day delayed, 60 h vs 120 h")
    v = q.query("days==6 and phase==0.25 and scale==1 and shared")
    print(pd.crosstab(v[60], v[120]))


if __name__ == "__main__":
    run()
