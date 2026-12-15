import hashlib
import re

from population import sbdb
from retrieve import cache, fetch, root


def run():
    data = sbdb()
    sample = data.loc[
        data.pdes.isin(["2006 RH120", "2020 CD3"]),
        ["pdes", "orbit_id", "A1", "A1_sigma"],
    ].copy()
    f = fetch(
        cache / "2020SO.txt",
        "https://ssd.jpl.nasa.gov/api/horizons.api",
        {"COMMAND": "'2020 SO'", "format": "text", "MAKE_EPHEM": "NO"},
        lambda s: "1966-084B" in s,
    )
    a1 = float(re.search(r"A1=\s+([-+.0-9E]+)", f).group(1))
    orbit_id = re.search(r"soln ref.= (JPL#\d+)", f).group(1)
    sample.loc["hardware"] = ["2020 SO", orbit_id, a1, float("nan")]
    sample["ratio_to_rh120"] = sample.A1 / float(
        sample.loc[sample.pdes == "2006 RH120", "A1"].iloc[0]
    )
    print(sample.to_string(index=False))
    sample.to_csv(root / "radial_controls.csv", index=False)
    with (root / "sha256.txt").open("w", encoding="utf-8") as out:
        for path in sorted(cache.iterdir()):
            if path.is_file():
                print(
                    hashlib.sha256(path.read_bytes()).hexdigest(),
                    " raw/" + path.name,
                    file=out,
                )


if __name__ == "__main__":
    run()
