"""Reproduce the dispersion budgets without reading any telescope samples."""
import argparse
import csv
from pathlib import Path

HIP = (114622, 13402, 118212, 62207, 54677, 56802)
OUT = Path(__file__).with_name("limits.csv")
DT = 1024 / 2_929_687.5  # seconds, as in ../collect.py
F0, WIDTH = 1926.26953125, 0.3662109375  # MHz, descending channel centres
K = 1 / 2.410331e-4  # s MHz^2 cm^3 / pc, Ahuja et al., equation 3


def catalog():
    import requests

    r = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={
        "-source": "I/311/hip2", "-out": "HIP,Plx,e_Plx", "-sort": "HIP",
        "HIP": ",".join(map(str, HIP))
    }, timeout=(10, 30))
    r.raise_for_status()
    rows = [s.split() for s in r.text.splitlines() if s and not s.startswith("#")]
    if rows[:2] != [["HIP", "Plx", "e_Plx"], ["mas", "mas"]]:
        raise ValueError("Unexpected Hipparcos columns or units")
    return [(int(h), float(p), float(e)) for h, p, e in rows[3:]]


def limit(lo, hi):
    """DM in pc cm^-3 for one sample of differential arrival time."""
    return DT / (K * (lo**-2 - hi**-2))


def calculate(stars):
    if sorted(row[0] for row in stars) != sorted(HIP):
        raise ValueError("Require one measurement per target")
    ref = limit(1420 - 8 * WIDTH, 1420 + 8 * WIDTH)
    edges = [F0 - (1024 - 0.5 + 16 * i) * WIDTH for i in range(33)]
    tiles = [limit(lo, hi) for hi, lo in zip(edges, edges[1:])]
    full = limit(edges[-1], edges[0])
    print(f"Band edges (MHz) {edges[-1]:.6f} to {edges[0]:.6f}")
    print(f"DM budgets (pc cm^-3) reference {ref:.6f}, "
          f"tiles {min(tiles):.6f} to {max(tiles):.6f}, band {full:.6f}")
    for hip, p, e in sorted(stars, key=lambda row: -row[1]):
        good = p > 0 and 0 < e < 0.1 * p
        yield dict(hip=hip, plx_mas=f"{p:.2f}", e_plx_mas=f"{e:.2f}",
                   distance_pc=f"{1000 / p:.4f}" if good else "",
                   dm_1420_max_pc_per_cm3=f"{ref:.6f}",
                   ne_1420_max_per_cm3=f"{ref * p / 1000:.5f}" if good else "",
                   ne_all_tiles_max_per_cm3=f"{min(tiles) * p / 1000:.5f}" if good else "",
                   ne_full_band_max_per_cm3=f"{full * p / 1000:.5f}" if good else "")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Regenerate from VizieR")
    if parser.parse_args().fetch:
        rows = list(calculate(catalog()))
        with OUT.open("w", newline="", encoding="ascii") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    else:
        with OUT.open(encoding="ascii") as f:
            saved = list(csv.DictReader(f))
        stars = [(int(r["hip"]), float(r["plx_mas"]), float(r["e_plx_mas"])) for r in saved]
        if [{k: str(v) for k, v in r.items()} for r in calculate(stars)] != saved:
            raise ValueError("Archived results differ from the calculation")
        print(f"Verified {len(saved)} rows against the saved parallaxes.")
