"""Screen period quartets without loading any radial velocities."""
from hashlib import md5
from itertools import combinations
import json
from pathlib import Path
from time import sleep

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree


HERE = Path(__file__).resolve().parent
CACHE = HERE / "scratch"
C = 299792.458  # km/s
FILES = {
    "prewhiten_all_cleaned.json": (46259208, "9416c65e13fbb67593f1740eb92bf52c"),
    "prewhiten_all.json": (69786112, "2ead7a18d0416901770d76146c5a9ed7"),
    "full_sample_prediction_paper.csv": (5322543, "7f37645688668b8be85b40690129ea71"),
    "ranked_table_revised.csv": (19155977, "e298588feb3c1e168b48d72333b8fa70"),
}


def fetch():
    CACHE.mkdir(exist_ok=True)
    for name, (size, digest) in FILES.items():
        path = CACHE / name
        if not path.exists():
            tmp = CACHE / (name + ".range")
            urls = [f"https://zenodo.org/api/records/12578015/files/{name}/content",
                    f"https://zenodo.org/records/12578015/files/{name}?download=1"]
            start = tmp.stat().st_size if tmp.exists() else 0
            while start < size:
                end = min(start + 8 * 2**20, size) - 1
                headers = {"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"}
                for trial in range(4):
                    try:
                        data = requests.get(urls[trial % 2], headers=headers, timeout=(15, 35))
                        data.raise_for_status()
                        break
                    except (requests.Timeout, requests.ConnectionError, requests.HTTPError) as err:
                        if trial == 3 or (err.response is not None and err.response.status_code < 500):
                            raise
                        sleep(3 * (trial + 1))
                if data.status_code == 200 and len(data.content) == size:
                    tmp.write_bytes(data.content)
                    break
                if (data.headers.get("Content-Range") != f"bytes {start}-{end}/{size}"
                        or len(data.content) != end - start + 1):
                    raise ValueError(f"Bad range for {name} at {start}")
                with tmp.open("ab") as out:
                    out.write(data.content)
                start = end + 1
                sleep(1)
            if md5(tmp.read_bytes()).hexdigest() != digest:
                raise ValueError(f"Bad Zenodo checksum for {name}")
            tmp.replace(path)
        if md5(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Bad cached checksum for {name}")


def geometry(p, e):
    """Return span, its equivalent speed error, normalized positions and covariance."""
    s = p[:, -1] - p[:, 0]
    x = (p[:, 1:3] - p[:, :1]) / s[:, None]
    r = e / s[:, None]
    v_err = C * np.hypot(r[:, 0], r[:, 3])
    jac = np.zeros((len(p), 2, 4))
    jac[:, :, 0] = x - 1
    jac[:, 0, 1] = jac[:, 1, 2] = 1
    jac[:, :, 3] = -x
    g = jac * r[:, None, :]
    return s, v_err, x, g @ g.transpose(0, 2, 1)


def compare(a, b):
    s1, e1, x1, cov1 = a
    s2, e2, x2, cov2 = b
    dv, err = C * np.log(s1 / s2), np.hypot(e1, e2)
    dx = (x1 - x2)[:, :, None]
    chi = (dx * np.linalg.solve(cov1 + cov2, dx)).sum(axis=(1, 2))
    ok = (chi <= 5.99) & (np.abs(dv) <= 300) & (np.abs(dv) >= np.maximum(40, 4 * err))
    return ok, chi, dv, err


def injections(p, e, seed=281901):
    """One best quartet per star, uniformly resampled. Keep nominal scoring errors."""
    rng = np.random.default_rng(seed)
    ids = rng.integers(len(p), size=10_000)
    p, e = p[ids], e[ids]
    z1, z2 = rng.standard_normal((2, *p.shape))
    scale = np.exp(100 / C)
    for noise in (1, 2):
        a = geometry((p + noise * e * z1) * scale, e * scale)
        b = geometry(p + noise * e * z2, e)
        ok, _, dv, err = compare(a, b)
        print(f"noise x{noise}: {ok.sum()} / {len(ok)} recovered, "
              f"median error {np.median(err):.2f} km/s, rms {np.std(dv):.2f} km/s")
        if noise == 1:
            nominal = int(ok.sum())
    return nominal


def candidate_pairs(q):
    """Conservative bounding box, followed by an exact two-dimensional test."""
    s, _, x, _ = q
    # One coordinate has variance <= (30^2 + 15^2)/c^2 per eligible quartet.
    # A two-star Mahalanobis distance <= sqrt(5.99) bounds both projections.
    limit = np.sqrt(5.99 * 2 * (30**2 + 15**2)) / C
    z = np.column_stack((x / limit, C * np.log(s) / 300))
    i, j = cKDTree(z).query_pairs(1.00000001, p=np.inf, output_type="ndarray").T
    keep, chi, dv, err = compare([a[i] for a in q], [a[j] for a in q])
    return i[keep], j[keep], chi[keep], dv[keep], err[keep]


def quartets(f, a, weakest, sectors):
    """Keep up to five resolved peaks per star, sorted by amplitude first."""
    t = 24 * max(1, sectors)
    modes = []
    for k in np.argsort(-a, kind="stable"):
        if not (5 <= f[k] <= 22 and 0 < a[k] < np.inf):
            continue
        if any(abs(f[k] - f[j]) < 2 / t for j in modes):
            continue
        modes.append(k)
        if len(modes) == 5:
            break
    for subset in combinations(modes, 4):
        i = sorted(subset, key=lambda k: -f[k])
        p = 86400 / f[i]
        gaps = np.diff(p)
        if gaps.min() < .03 * (p[3] - p[0]) or gaps.max() < 1.5 * gaps.min():
            continue
        sigma_f = np.maximum(.01, np.sqrt(3) * weakest / (3 * np.pi * a[i])) / t
        yield p, p * sigma_f / f[i]


def load():
    meta = pd.read_csv(CACHE / "ranked_table_revised.csv").set_index("dr3_source_id")
    assert meta.index.is_unique
    visits = pd.read_csv(CACHE / "full_sample_prediction_paper.csv")
    count = visits.groupby("dr3_source_id").sector.nunique().to_dict()
    full = json.loads((CACHE / "prewhiten_all.json").read_bytes())
    floor = {int(k): min((a for a in v["amplitude"] if 0 < a < np.inf), default=np.nan)
             for k, v in full.items()}
    del full
    cleaned = json.loads((CACHE / "prewhiten_all_cleaned.json").read_bytes())
    print("Targets, sector records, clean lists, raw lists:",
          len(meta), len(visits), len(cleaned), len(floor))
    clean_ids = set(map(int, cleaned))
    print("Clean lists outside ranking, without sector data:",
          len(clean_ids - set(meta.index)), len(clean_ids - count.keys()))
    print("Ranked targets without clean list:", len(set(meta.index) - clean_ids))
    meta = meta.reindex(sorted(clean_ids))
    ids, periods, errors = [], [], []
    for key in sorted(cleaned, key=int):
        source = int(key)
        item = cleaned[key]
        f, a = (np.array(item[col], float) for col in ("frequency", "amplitude"))
        if len(f) < 4:
            continue
        assert np.isfinite(floor[source])
        for p, e in quartets(f, a, floor[source], count.get(source, 1)):
            ids.append(source)
            periods.append(p)
            errors.append(e)
    meta["nsector"] = pd.Series(count).reindex(meta.index).fillna(1).astype(int)
    return meta, np.array(ids), np.array(periods), np.array(errors)


def viable(ids, p, e):
    s, v_err, _, _ = geometry(p, e)
    interior = C * e[:, 1:3].max(axis=1) / s
    ok = (v_err <= 15) & (interior <= 30)
    # One row per star for sensitivity tests, retaining catalogue order in ties.
    order = np.argsort(v_err, kind="stable")
    selected = order[ok[order]]
    best = selected[np.unique(ids[selected], return_index=True)[1]]
    return ok, best


def audit(ids, p):
    """Check that the most precise qualifying quartets are above threshold."""
    full = json.loads((CACHE / "prewhiten_all.json").read_bytes())
    last = [np.ravel(v["fap"])[-1] for v in full.values() if v["fap"]]
    print("Final raw peak FAP > 1%:", np.sum(np.array(last) > .01), "/", len(last))
    faps = []
    for source, periods in zip(ids, p):
        item = full[str(source)]
        df = abs(86400 / periods[:, None] - np.array(item["frequency"]))
        assert df.min(axis=1).max() < 1e-10
        faps.extend(np.ravel(item["fap"])[df.argmin(axis=1)])
    print("Largest FAP among best qualifying quartets:", max(faps, default=np.nan))


def main():
    fetch()
    meta, ids, p, e = load()
    ok, best = viable(ids, p, e)
    stars = np.unique(ids)
    print("Stars with eligible geometry, quartets:", len(stars), len(p))
    print("Stars with eligible precision, quartets:", len(best), ok.sum())
    print("Sectors, total, geometry, precision")
    for n in sorted(meta.nsector.unique()):
        print(n, (meta.nsector == n).sum(), (meta.loc[stars, "nsector"] == n).sum(),
              (meta.loc[ids[best], "nsector"] == n).sum())
    for factor in (.5, 1., 2.):
        print(f"Precision gate only at {factor:g} x nominal errors:",
              len(viable(ids, p, e * factor)[1]))
    audit(ids[best], p[best])
    recovered = injections(p[best], e[best]) if len(best) else 0
    if len(best) < 500 or recovered < 5000:
        print("Stop before searching real pairs or retrieving velocities.")
        return
    q = geometry(p[ok], e[ok])
    i, j, chi, dv, err = candidate_pairs(q)
    print("Numerical matches before sky filtering:", len(i))
    ordered = np.argsort(chi, kind="stable")
    pairs = {}
    for k in ordered:
        a, b = ids[ok][[i[k], j[k]]]
        if a == b or (a, b) in pairs:
            continue
        ra, dec = np.radians(meta.loc[[a, b], ["ra", "dec"]].values.T)
        if not np.isfinite([ra, dec]).all():
            raise ValueError(f"Missing sky coordinates for {a} or {b}")
        cos_d = np.sin(dec).prod() + np.cos(dec).prod() * np.cos(ra[1] - ra[0])
        if cos_d >= np.cos(np.radians(5)):
            continue
        pairs[a, b] = [chi[k], dv[k], err[k]]
    print("Unique matches beyond 5 deg:", len(pairs))
    for pair, values in pairs.items():
        print(*pair, *values)


if __name__ == "__main__":
    main()
