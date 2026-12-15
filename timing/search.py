"""Search short phase excursions followed by restoration of a fitted ephemeris."""

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from sources import ROOT, tables

SPLIT = 790.0  # BJD - 2454900
TOP = 10
SEED = 872301
OFFSETS = np.arange(-11, 12)


def mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def sample(d):
    """Apply the training error floor to both halves. Never filter on O-C itself."""
    d = (
        d[(d.Over == 0) & np.isfinite(d.err) & np.isfinite(d.oc) & (d.err > 0)]
        .sort_values("N")
        .copy()
    )
    early = d[d.tn < SPLIT]
    if len(early) < 45:
        return None
    med = early.err.median()
    d = d[d.err <= 2 * med].copy()
    early = d[d.tn < SPLIT]
    if min(len(early), len(d) - len(early)) < 45:
        return None
    dy = np.diff(early.oc)[np.diff(early.N) == 1]
    if len(dy) < 10:
        return None
    floor = max(0.8 * med, mad(dy) / np.sqrt(2))
    d["sigma"] = np.maximum(d.err, floor)
    return d


class Windows:
    """Precompute the sparse normal equations for every admissible window."""

    def __init__(self, d):
        self.data = d.reset_index(drop=True)
        self.n = d.N.to_numpy(dtype=int)
        self.t = d.tn.to_numpy(float)
        self.y = d.oc.to_numpy(float)
        self.e = d.sigma.to_numpy(float)
        self.flags = d.Out.to_numpy(dtype=int)
        full = np.full(np.ptp(self.n) + 1, -1)
        full[self.n - self.n.min()] = np.arange(len(self.n))
        arr = np.lib.stride_tricks.sliding_window_view(full, 23)
        present = arr >= 0
        ok = (
            (present[:, :10].sum(axis=1) >= 6)
            & (present[:, 13:].sum(axis=1) >= 6)
            & present[:, 9:14].all(axis=1)
        )
        self.idx = arr[ok]
        self.count = len(self.idx)
        if not self.count:
            return
        self.centers = self.n[self.idx[:, 11]]
        self.mid = self.idx[:, 10:13]
        self.edges = self.idx[:, [9, 13]]
        self.mflag = np.any(self.flags[self.mid] != 0, axis=1)
        self.nwing = (self.idx >= 0).sum(axis=1)[:, None] - 3
        w = np.where(self.idx < 0, 0.0, self.e[self.idx] ** -2)
        x = OFFSETS
        left = w * (x < -1)
        right = w * (x > 1)
        wings = left + right
        self.pre, self.post, self.shared = [self.cov(u) for u in (left, right, wings)]
        self.gather = [
            self.operator(v) for v in (left, left * x, right, right * x, wings)
        ]
        self.w0 = w[:, 10:13]
        self.norm = self.w0.sum(axis=1, keepdims=True)
        self.x0 = (self.w0 * x[10:13]).sum(axis=1, keepdims=True) / self.norm
        a, b, c = self.shared
        self.se = np.sqrt(1 / self.norm + a + 2 * self.x0 * b + self.x0**2 * c)

    def cov(self, w):
        a, b, c = [(w * OFFSETS**i).sum(axis=1, keepdims=True) for i in range(3)]
        det = a * c - b * b
        return c / det, -b / det, a / det

    def operator(self, w):
        r, c = np.nonzero(w)
        return csr_matrix(
            (w[r, c], (r, self.idx[r, c])), shape=(self.count, len(self.n))
        )

    @staticmethod
    def solve(cov, m0, m1):
        a, b, c = cov
        return a * m0 + b * m1, b * m0 + c * m1

    def score(self, values=None, details=False):
        y = self.y[:, None] if values is None else values
        ml, pl, mr, pr = [op @ y for op in self.gather[:4]]
        a1, b1 = self.solve(self.pre, ml, pl)
        a2, b2 = self.solve(self.post, mr, pr)
        a, b = self.solve(self.shared, ml + mr, pl + pr)
        explained = a * (ml + mr) + b * (pl + pr)
        q_return = a1 * ml + b1 * pl + a2 * mr + b2 * pr - explained
        q_wings = (self.gather[4] @ (y * y) - explained) / (self.nwing - 2)
        adj1 = (y[self.edges[:, 0]] - a + 2 * b) / self.e[self.edges[:, 0], None]
        adj2 = (y[self.edges[:, 1]] - a - 2 * b) / self.e[self.edges[:, 1], None]
        restore = (
            (q_return <= 2.30)
            & (q_wings <= 2)
            & (np.maximum(abs(adj1), abs(adj2)) <= 2)
        )
        parts = [y[self.mid[:, j]] - a - (j - 1) * b for j in range(3)]
        delta = sum(self.w0[:, j, None] * v for j, v in enumerate(parts)) / self.norm
        q_step = sum(
            self.w0[:, j, None] * (v - delta) ** 2 for j, v in enumerate(parts)
        )
        same = (np.minimum.reduce(parts) > 0) | (np.maximum.reduce(parts) < 0)
        valid = restore & (q_step <= 4.61) & same
        score = np.where(valid, delta / self.se, 0.0)
        if not details:
            return score
        record = {
            "N": self.centers,
            "tn": self.t[self.mid[:, 1]],
            "score": score[:, 0],
            "amplitude": delta[:, 0],
            "error": self.se[:, 0],
            "q_return": q_return[:, 0],
            "q_wings": q_wings[:, 0],
            "q_step": q_step[:, 0],
            "phase_pre": a1[:, 0],
            "phase_post": a2[:, 0],
            "slope_pre": b1[:, 0],
            "slope_post": b2[:, 0],
            "wing_intercept": a[:, 0],
            "wing_slope": b[:, 0],
            "adjacent_pre": adj1[:, 0],
            "adjacent_post": adj2[:, 0],
            "center_flag": self.mflag,
        }
        return pd.DataFrame(record)

    def best(self, sign=0):
        df = self.score(details=True)
        metric = df.score * sign if sign else df.score.abs()
        if metric.max() <= 0:
            return {"score": 0.0}
        return df.loc[metric.idxmax()].to_dict()


def population():
    events, meta = tables()
    out = {}
    for k, d in events.groupby("KOI"):
        if len(d) < 90:
            continue
        d = sample(d)
        if d is None:
            continue
        w = [Windows(d[d.tn < SPLIT]), Windows(d[d.tn >= SPLIT])]
        if all(a.count for a in w):
            assert meta.at[k, "KIC"] == meta.at[k, "kepid"]
            out[k] = w
    return out, meta


def measure(raw, meta):
    rows = []
    for k, (early, late) in raw.items():
        m = meta.loc[k]
        cohort = m.koi_disposition if m.SNR >= 10 else "LOW SNR"
        first = early.best()
        second = (
            late.best(np.sign(first["score"])) if first["score"] else {"score": 0.0}
        )
        info = {
            "KOI": k,
            "KIC": m.KIC,
            "name": m.kepler_name,
            "cohort": cohort,
            "period": m.Per,
            "SNR": m.SNR,
            "long_ttv": m.long_ttv,
            "resonant_pair": m.resonant_pair,
            "n_early": len(early.n),
            "n_late": len(late.n),
            "windows_early": early.count,
            "windows_late": late.count,
            "early": abs(first["score"]),
            "late": abs(second["score"]),
            "repeated": min(abs(first["score"]), abs(second["score"])),
        }
        for p, r in (("a", first), ("b", second)):
            info.update({p + "_" + key: v for key, v in r.items()})
        rows.append(info)
    return (
        pd.DataFrame(rows)
        .sort_values(["early", "KOI"], ascending=[False, True])
        .reset_index(drop=True)
    )


def main():
    raw, meta = population()
    results = measure(raw, meta)
    results.to_csv(ROOT / "ranked.csv", index=False, float_format="%.10g")
    p = results[results.cohort == "CONFIRMED"]
    print(
        results.groupby("cohort").agg(
            {
                "KOI": "size",
                "KIC": "nunique",
                "n_early": "sum",
                "n_late": "sum",
                "windows_early": "sum",
                "windows_late": "sum",
                "early": "max",
                "repeated": "max",
            }
        )
    )
    cols = [
        "KOI",
        "name",
        "SNR",
        "period",
        "early",
        "late",
        "a_amplitude",
        "b_amplitude",
        "a_center_flag",
        "b_center_flag",
        "a_N",
        "b_N",
        "long_ttv",
    ]
    print(p[cols].head(TOP).round(3).to_string(index=False))
    print(p.nlargest(3, "repeated")[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
