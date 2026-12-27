"""Small witness set for screening all strong pairs without the full archive."""

import pandas as pd
from search import nights, queue, write


def main():
    blocks = []
    counts = []
    for q in queue().index:
        stars, d, _ = nights(q)
        d["q"] = q
        strong = abs(d.flux - 1) >= 0.08
        strong &= abs(d.flux - 1) >= 3 * d.error
        n = strong.groupby(d.group).transform("sum")
        keep = d[n >= 2].copy()
        counts.append(
            {
                "q": q,
                "dips": (strong & (d.flux < 1)).sum(),
                "rises": (strong & (d.flux > 1)).sum(),
                "multi": keep.group.nunique(),
                "single": (strong & (n == 1)).sum(),
            }
        )
        keep["ra"] = stars.ra.values[keep.i]
        keep["dec"] = stars.dec.values[keep.i]
        blocks.append(
            keep[["q", "oid", "ra", "dec", "sector", "hmjd", "flux", "error"]]
        )
    out = pd.concat(blocks, ignore_index=True)
    stats = pd.DataFrame(counts)
    print(stats.sum().to_dict(), len(out))
    write(out, "tails")
    write(stats, "counts")


if __name__ == "__main__":
    main()
