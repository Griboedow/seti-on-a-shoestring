"""Check whether short bright excursions favor predicted sight lines."""
import numpy as np
import pandas as pd

from geometry import LABELS, windows
from search import get_weights, prepare, pvalue, SIM
from sources import CACHE


def main():
    t, _, _, _, parts = prepare()
    with np.load(CACHE / "diagnostic_pixels.npz") as d:
        hits, flux, valid = d["triggers"], d["compact"], d["usable"]
    peaks = np.array([group[np.argmax(flux[group])] for group in windows(hits, gap=92)])
    assert valid[peaks].all()
    weights = get_weights()
    systems = np.vstack([weights, np.max(weights, axis=0)])
    rng = np.random.default_rng(59122)
    null = np.zeros((SIM, len(systems)))
    for segments in parts:
        for sl in segments:
            days = np.flatnonzero(valid[sl]) + sl.start
            events = peaks[(peaks >= sl.start) & (peaks < sl.stop)]
            if not len(events):
                continue
            # A common cyclic offset in the list of available samples keeps
            # the number of flare peaks and their within-day ordering fixed.
            offset = rng.integers(len(days), size=SIM)
            for k in np.searchsorted(days, events):
                null += systems[:, days[(k + offset) % len(days)]].T
    obs = systems[:, peaks].sum(axis=1)
    means = null.mean(axis=0)
    scales = np.maximum(null.std(axis=0), 1.e-10)
    z = (obs - means)/scales
    corrected = ((null[:,:-1] - means[:-1]) / scales[:-1]).max(axis=1)
    stats = pd.DataFrame(dict(direction=LABELS+["any"], weighted_peaks=obs,
                              expected=means, score=z, p=pvalue(null, obs),
                              p_max42=[pvalue(corrected, a) for a in z[:-1]]+[None]))
    stats.to_csv("flare_rates.csv", index=False, float_format="%.9g")
    idx = np.argmax(weights[:, peaks], axis=0)
    series = pd.DataFrame(dict(peak_bjd_offset=t[peaks], excess_percent=flux[peaks]/1e4,
               maximum_weight=weights[idx, peaks],
               leading_direction=[LABELS[k] if weights[k, i] > 0 else "" for k, i in zip(idx, peaks)]))
    series.to_csv("flare_peaks.csv", index=False, float_format="%.12g")
    print(stats.nlargest(3,"score").round(4).to_string(index=False))
    print(stats[stats.direction.isin(["d>c","any"])].round(5).to_string(index=False))


if __name__ == "__main__":
    main()
