"""Receiver for two simultaneous phase tracks on a known, uncompressed return clock."""
import numpy as np


MINIMUM = 24


def visibility(x, off):
    """Return one simultaneous mask per native tick. No time-axis compaction."""
    sigma = np.sqrt(np.mean(abs(off)**2, axis=-1)/2)
    return (abs(x) >= 5*sigma[:, None]).all(axis=0)


def support(good, cut):
    """True consecutive packet pairs and lagged pairs, separately on each side of cut."""
    good = np.asarray(good, dtype=bool)
    assert good.ndim == 1 and 0 < cut < len(good)
    t = np.arange(0, len(good)-3, 4)
    result = []
    for inside in (t+3 < cut, t >= cut):
        complete = t[inside]
        keep = good[complete[:, None]+[0, 1, 3]].all(axis=1)
        used = complete[keep]
        info = dict(scheduled=len(complete), packets=len(used))
        sets = {"packets": used}
        for lag in (1, 2, 31):
            starts = used[np.isin(used+4*lag, used)]
            sets[f"lag{lag}"] = starts
            info[f"lag{lag}"] = len(starts)
        for key, base in (("four", used), ("four_pairs", sets["lag1"])):
            sets[key] = base[good[base+2]]
            info[key] = len(sets[key])
        info["core"] = min(info[k] for k in ("packets", "lag1", "lag2")) >= MINIMUM
        info["long"] = info["lag31"] >= MINIMUM
        info["optional"] = min(info["four"], info["four_pairs"]) >= MINIMUM
        result.append((sets, info))
    return result


def average(a):
    if not a.shape[-1]:
        return np.full(a.shape[:-1], np.nan)
    return a.mean(axis=-1)


def moment(a):
    return average(np.exp(1j*a))


def evaluate(q, mask, cut):
    """q has shape (trials, 2, ticks) or (2, ticks). Unsupported decisions are None."""
    q = np.asarray(q, dtype=float)
    if q.ndim == 2:
        q = q[None, :, :]
    assert q.shape[1:] == (2, len(mask))
    origin = None
    stats, flags = [], []
    for sets, info in support(mask, cut):
        t = sets["packets"]
        r = 2*q[..., t] - 3*q[..., t+1] + q[..., t+3]
        signs = np.sin(r) >= 0
        positive = average(signs)
        def slope(j):
            return q[..., j+1]-q[..., j]
        def free(j):
            return 2*q[..., j]+q[..., j+1]
        j = sets["lag1"]
        bridge = free(j+4) - free(j+3)
        span = free(j+3) - free(j)
        if origin is None:
            origin = np.angle(moment(bridge))
        k = sets["lag2"]
        delta = slope(k+8)-slope(k)
        l = sets["lag31"]
        # Reduce simultaneous bands in the less favorable direction.
        score = dict(cos2=average(np.cos(2*r)).min(axis=1),
                     cos4=abs(average(np.cos(4*r))).max(axis=1),
                     agreement=average(signs[:, 0] == signs[:, 1]),
                     minority=np.minimum(positive, 1-positive).min(axis=1),
                     a=abs(moment(slope(t))).max(axis=1),
                     b=average(np.cos(bridge-origin[..., None])).min(axis=1),
                     f=average(np.cos(span-3*origin[..., None])).min(axis=1),
                     lag2=abs(moment(delta)).max(axis=1),
                     lag2_h4=abs(moment(4*delta)).max(axis=1),
                     lag31_h4=abs(moment(4*(slope(l+124)-slope(l)))).max(axis=1))
        # Only this optional diagnostic consults the extra angle.
        u, v = sets["four"], sets["four_pairs"]
        aux = q[..., u+1] - 2*q[..., u+2] + q[..., u+3]
        cancel = (2*q[..., v] + q[..., v+1] - 6*q[..., v+2]
                  + q[..., v+3] + 2*q[..., v+4])
        score.update(curvature=abs(moment(aux)).max(axis=1),
                     cancellation=average(np.cos(cancel)).min(axis=1))
        displacement = ((score["cos2"] >= .4) & (score["cos4"] <= .35) &
                        (score["agreement"] >= .8) & (score["minority"] >= .2))
        basic = displacement & (score["a"] <= .45) & (score["lag2"] <= .50) & (score["b"] >= .70)
        span_ok = basic & (score["f"] >= .70)
        primary = span_ok & (score["lag2_h4"] <= .50)
        optional = (score["curvature"] <= .50) & (score["cancellation"] >= .70)
        ok = dict(displacement=displacement, basic=basic, with_f=span_ok,
                  primary=primary, long=primary & (score["lag31_h4"] <= .50),
                  optional=optional, combined=primary & optional)
        required = {key: info["core"] for key in ok}
        required["displacement"] = info["packets"] >= MINIMUM
        required["long"] &= info["long"]
        required["optional"] = info["optional"]
        required["combined"] &= info["optional"]
        stats.append(score)
        flags.append({key: value if required[key] else None for key, value in ok.items()})
    joint = {key: (None if flags[0][key] is None or flags[1][key] is None
                   else flags[0][key] & flags[1][key]) for key in flags[0]}
    return joint, stats
