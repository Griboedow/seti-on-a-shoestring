import pandas as pd

from population import sbdb
from retrieve import cache, fetch, root


def postarc():
    d = sbdb()
    summary = []
    for _, row in d[d.A3_snr.ge(3)].iterrows():
        name = row.pdes.replace(" ", "")
        file = name + ".rwo"
        data = fetch(
            cache / file,
            "https://neo.ssa.esa.int/PSDB-portlet/download",
            {"file": file},
            lambda s: "END_OF_HEADER" in s,
        )
        obs = [
            l for l in data.splitlines() if not l.startswith("!") and l[14:15] == "O"
        ]
        later = [l for l in obs if l[20:30].replace(" ", "-") > row.last_obs]
        summary.append(
            dict(
                target=row.pdes,
                jpl_orbit=row.orbit_id,
                jpl_last=row.last_obs,
                nopt_esa=len(obs),
                nopt_after=len(later),
                stations_after=",".join(sorted({l[183:186] for l in later})),
                dates_after=",".join(
                    sorted({l[20:30].replace(" ", "-") for l in later})
                ),
            )
        )
    frame = pd.DataFrame(summary)
    frame.to_csv(root / "after_arc.csv", index=False)
    print(frame.to_string(index=False))


if __name__ == "__main__":
    postarc()
