"""One fixed TESScut at a time with the repository TESS trajectory."""

import hashlib
import json
import sys
import time

import numpy as np
import pandas as pd
import requests
from acquire import PRIOR, ROOT, SCR

sys.path.insert(0, str(PRIOR))
import movie

movie.ROOT = ROOT
movie.SCR = SCR
movie.SIZE = 15
movie.HALF = 7


class StagedCutouts(requests.Session):
    """Reuse the service-generated redirect if the transient failure is in storage."""

    def get(self, url, **kwargs):
        reply = super().get(url, **kwargs)
        if (
            reply.status_code == 503
            and reply.history
            and reply.url.startswith(
                "https://stpubdata.s3.amazonaws.com/tess/public/staged_cutouts/"
            )
        ):
            final = reply.url
            reply.close()
            print(
                "Storage unavailable, retaining the staged cutout for one delayed retry.",
                flush=True,
            )
            time.sleep(120)
            reply = super().get(final, timeout=(30, 240))
        return reply


def main():
    src = ROOT / "nominations.csv"
    assert (
        hashlib.sha256(src.read_bytes()).hexdigest()
        == "1f5adbbc3faffa7c56188045688a8d832e72a6af6a022cc15cbd9a872cb47ea7"
    )
    adjacent = ROOT / "short_nominations.csv"
    if "--adjacent" in sys.argv:
        assert (
            hashlib.sha256(adjacent.read_bytes()).hexdigest()
            == "1ae2843367e48153fb9ec4f979c982d6ac75c0aac78bc98544b1537bafbf6705"
        )
        src = adjacent
    rows = list(pd.read_csv(src).itertuples(index=False))
    with StagedCutouts() as session:
        for pause in [0, 40, 120]:
            if all((SCR / f"m{r.rank}.npz").exists() for r in rows):
                break
            time.sleep(pause)
            for r in rows:
                p = SCR / f"m{r.rank}.npz"
                if p.exists():
                    continue
                try:
                    m, info = movie.cutout(session, r)
                    p.with_suffix(".json").write_text(json.dumps(info, default=float))
                    np.savez(p, **m)
                except requests.RequestException as exc:
                    print(
                        "Failed", r.rank, type(exc).__name__, str(exc)[:155], flush=True
                    )
                    if "503" in str(exc):
                        time.sleep(120)
                time.sleep(1.0)
    data = [json.loads(p.read_text()) for p in sorted(SCR.glob("m*.json"))]
    pd.DataFrame(data).to_csv(ROOT / "registry.csv", index=False, float_format="%.14g")


if __name__ == "__main__":
    main()
