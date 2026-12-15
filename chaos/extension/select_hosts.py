"""Select complete multiplanet sequences from log and catalogue metadata."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent
ROOT = PILOT.parent
CACHE = HERE / "scratch"
sys.path.insert(0, str(PILOT))
import archive
from archive import read, save


def schedule():
    pilot = read(PILOT / "archive.csv")
    hosts = defaultdict(set)
    for r in read(ROOT / "carriers/matches.csv"):
        if r["pl_controv_flag"] == "0" and r["hip_name"].replace(" ", "") == r["name"]:
            hosts[r["name"]].add(r["pl_name"])
    log = sorted(read(ROOT / "network/scans.csv"), key=lambda r: (r["run"], float(r["mjd"])))
    stars = {}
    for i, first in enumerate(log):
        star = first["name"]
        if len(hosts[star]) < 2 or any(r["source"] == star for r in pilot):
            continue
        g = log[i:i + 6]
        if len({r["run"] for r in g}) != 1 or [r["on"] for r in g] != ["True", "False"] * 3:
            continue
        if {r["name"] for r in g[::2]} != {star} or len({r["name"] for r in g}) != 4:
            continue
        if not all(r["name"].startswith("HIP") and r["name"][3:].isdigit() for r in g):
            continue
        t = [float(r["mjd"]) for r in g]
        if not all(295 <= (b - a) * 86400 <= 450 for a, b in zip(t, t[1:])):
            continue
        if any(s["name"] == p["source"] and abs(float(s["mjd"]) - float(p["mjd"])) * 86400 < 2.1
               for s in g for p in pilot):
            continue
        if star not in stars or t[0] < float(stars[star][0]["mjd"]):
            stars[star] = g
    for star in sorted(stars, key=lambda s: int(s[3:])):
        for i, r in enumerate(stars[star]):
            yield dict(key=f"{star}_{i}", star=star, planets=" / ".join(sorted(hosts[star])),
                       run=r["run"], source=r["name"], log_mjd=r["mjd"])


def main():
    CACHE.mkdir(exist_ok=True)
    archive.CACHE = CACHE
    rows = list(schedule())
    save(HERE / "schedule.csv", rows)
    names = sorted({r["source"] for r in rows})
    print(len(rows)//6, "targets,", len(names), "pointings", flush=True)
    with ThreadPoolExecutor(4) as pool:
        db = dict(zip(names, pool.map(archive.lookup, names)))
    files = []
    for r in rows:
        matches = [x for x in db[r["source"]] if x["telescope"] == "GBT"
                   and x["target"] == r["source"] and x["url"].endswith(".0001.h5")
                   and abs(x["mjd"] - float(r["log_mjd"])) * 86400 < 2.1]
        if len(matches) != 1:
            print("Unavailable", r["key"], len(matches))
            continue
        m = matches[0]
        files.append(dict(key=r["key"], source=r["source"], mjd=m["mjd"],
                          url=m["url"], bytes=m["size"], md5=m["md5sum"]))
    urls = {r["url"] for r in files}
    if len(urls) != len(files) or urls.intersection(r["url"] for r in read(PILOT / "archive.csv")):
        raise ValueError("Repeated scan")
    save(HERE / "archive.csv", files)
    print(len(files), "distinct high-time scans")


if __name__ == "__main__":
    main()
