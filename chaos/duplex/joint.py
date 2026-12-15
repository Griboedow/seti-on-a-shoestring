"""Score the two local readouts in Wagemakers et al. Figure 5."""
import json

import numpy as np

from traces import HERE, load, edges


def midpoints(stable, labels):
    ix = np.flatnonzero(stable)
    change = (np.diff(ix) > 1) | np.any(np.diff(labels[ix], axis=0) != 0, axis=1)
    runs = np.split(ix, 1 + np.flatnonzero(change))
    use = np.zeros_like(stable)
    for r in runs:
        if len(r):
            use[r[len(r) // 2]] = True
    return use


def measure(y, x, shifts=False):
    """Detect high/low at each output, or add first and count high commands."""
    e = x - y
    hard = x >= .5
    k = y.sum(axis=1)
    analog = np.searchsorted([.5, 1.5], x.sum(axis=1), side="right")
    digital = hard.sum(axis=1)
    bad = y != hard
    a, d = analog != k, digital != k
    powers = np.mean(e ** 2, axis=0)
    total = np.mean(e.sum(axis=1) ** 2)
    item = {
        "n": len(k), "errors": bad.sum(axis=0).tolist(),
        "joint_errors": int(bad.any(axis=1).sum()),
        "analog_errors": int(a.sum()), "digital_errors": int(d.sum()),
        "rescued": int((~a & d).sum()), "lost": int((a & ~d).sum()),
        "count_disagreements": int((analog != digital).sum()),
        "mean": np.mean(e, axis=0).tolist(), "mse": powers.tolist(),
        "cross": float(np.mean(e[:, 0] * e[:, 1])),
        "sum_mse": float(total), "ratio": float(np.sqrt(total / powers.sum())),
        "r": float(np.corrcoef(e.T)[0, 1]) if len(e) > 1 and e.std(0).min() else None,
    }
    if shifts:
        # Preserve signal order apart from a circular offset in retained indices.
        errors = [np.mean((e[:, 0] + np.roll(e[:, 1], j)) ** 2) for j in range(1, len(e))]
        item["shifts_beaten"] = int(np.sum(np.array(errors) > total))
    return item


def confusion(y, x):
    result = {}
    for key, a, b, count in [
        ("blue", y[:, 0], x[:, 0] >= .5, 2),
        ("red", y[:, 1], x[:, 1] >= .5, 2),
        ("joint", y @ [2, 1], (x >= .5) @ [2, 1], 4),
        ("analog", y.sum(1), np.digitize(x.sum(1), [.5, 1.5]), 3),
        ("digital", y.sum(1), (x >= .5).sum(1), 3),
    ]:
        result[key] = np.bincount(count * a + b, minlength=count**2).reshape(count, count).tolist()
    return result


def calibrate(data, copies=False, shift=0.):
    t = 2.44 + (np.arange(1750) + .5) * .0004
    cmd = [data[k] for k in (("blue_copy", "red_copy") if copies else ("ma", "mb"))]
    valid = np.ones(t.shape, bool)
    measured = []
    for c in ("blue", "red"):
        u, v = data[c].T
        valid &= ((t + shift >= u.min()) & (t + shift <= u.max()))
        measured.append(np.interp(t + shift, u, v))
    x = np.array(measured).T
    y = np.array([(np.searchsorted(edges(c), t) + int(c[0, 1] == c[:, 1].max())) % 2
                  for c in cmd]).T
    stable = np.abs(t[:, None] - np.concatenate(list(map(edges, cmd)))).min(axis=1) >= .002
    fit = stable & valid & (np.arange(len(t)) < 700)
    test = valid & (np.arange(len(t)) >= 710)
    means = np.array([[x[fit & (y[:, i] == j)].mean(axis=0) for j in (0, 1)]
                      for i in range(2)])
    low = np.diag(means[:, 0])
    diff = means[:, 1] - means[:, 0]
    if diff.diagonal().min() <= 0:
        raise ValueError("No direct positive response in both panels")
    info = {"fit_n": int(fit.sum()), "low": low.tolist(), "contrast": diff.T.tolist()}
    return y, (x - low) / diff.diagonal(), test & stable, test, info, x


def audit(data):
    y, x, keep, test, info, volts = calibrate(data)
    final = {"calibration": info}
    groups = {}
    state = y @ [2, 1]
    sub = x.copy()
    for i in range(4):
        z = keep & (state == i)
        if z.any():
            groups[f"{i:02b}"] = measure(y[z], x[z])
            sub[z] -= (x[z] - y[z]).mean(axis=0)
    final["states"] = groups
    final["confusion"] = confusion(y[keep], x[keep])
    for key, k in [
        ("stable", keep), ("full", test), ("runs", midpoints(keep, y)),
        ("first", keep & (np.arange(len(x)) < 1230)),
        ("second", keep & (np.arange(len(x)) >= 1230)),
        ("equal", keep & (y[:, 0] == y[:, 1])), ("different", keep & (y[:, 0] != y[:, 1])),
    ]:
        final[key] = measure(y[k], x[k], key == "stable")
    final["centered"] = measure(y[keep], sub[keep], True)
    low, high = [np.array([f(data[c][:, 1]) for c in ("ma", "mb")]) for f in (min, max)]
    final["drawn"] = measure(y[keep], ((volts - low) / (high - low))[keep])
    for key, args in [("copies", {"copies": True}), ("early", {"shift": -.0004}),
                      ("late", {"shift": .0004})]:
        a, b, sel, _, cal, _ = calibrate(data, **args)
        final[key] = measure(a[sel], b[sel])
        final[key]["calibration"] = cal
    final.update(synthetic(y[keep]))
    return final


def synthetic(y):
    g = np.random.default_rng(40125).normal(0, .35, y.shape)
    return {name: measure(y, y + z) for name, z in
            [("opposite", g[:, :1] * [1, -1]), ("common", g[:, :1] * [1, 1]),
             ("independent", g)]}


if __name__ == "__main__":
    results = audit(load())
    (HERE / "joint.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    for key, s in results.items():
        if "n" in s:
            print(key, s["n"], s["errors"], s["analog_errors"], s["digital_errors"],
                  round(s["r"], 4), round(s["ratio"], 4), s.get("shifts_beaten"))
        elif key != "states":
            print(key, s)
