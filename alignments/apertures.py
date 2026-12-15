"""Check aperture artifacts and flare contamination in the strongest windows."""
import numpy as np
import pandas as pd
from astropy.io import fits

from geometry import LABELS, DT, windows
from orbit import photometry
from search import get_weights, prepare, residual, full_range, CLIP
from sources import CACHE


def extract_pixels():
    q = photometry()
    with fits.open(CACHE / "target.fits.gz", memmap=False) as ff:
        assert ff[0].header["OBJECT"] == "EPIC 200164267"
        assert ff[2].data.shape == (11, 11) and np.all((ff[2].data & 2) != 0)
        data = ff[1].data
        assert np.array_equal(data["CADENCENO"], q["CADENCENO"])
        assert np.nanmax(abs(data["TIME"] - q["TIME"])) < .000001
        frame = data["FLUX"].astype(float)
    rr, cc = np.indices(frame.shape[1:])
    inner = (abs(rr - 4) <= 2) & (abs(cc - 5) <= 2)
    outer = (rr <= 1) | (rr >= 9) | (cc <= 1) | (cc >= 9)
    assert inner.sum() == 25 and outer.sum() == 72 and not (inner & outer).any()
    ok = np.isfinite(frame).all(axis=(1, 2))
    sky = np.full(len(frame), np.nan)
    sky[ok] = np.median(frame[ok][:, outer], axis=1)
    target = np.sum(frame[:, inner], axis=1) - 25*sky
    # Compare independent pixel sums with the pipeline aperture flux.
    valid = ok & np.isfinite(q["SAP_FLUX"]) & (q["SAP_QUALITY"] == 0)
    aperture = frame[valid].sum(axis=(1, 2))
    assert np.median(abs(aperture - q["SAP_FLUX"][valid])) < .01
    np.savez_compressed(CACHE / "compact.npz", sky=sky, target=target)
    return sky, target, frame


def flare_flags(compact, valid, sigma):
    # This intentionally aggressive secondary veto could also remove a real
    # transmitter. The primary search never uses the additional veto.
    high = (compact > 5*sigma) & valid
    neighbor = (compact > 2*sigma) & valid
    strongest = high & (np.roll(neighbor, 1) | np.roll(neighbor, -1))
    flags = np.zeros(len(compact), dtype=bool)
    for k in np.flatnonzero(strongest):
        flags[max(0,k-8):k+93] = True
    return flags, strongest


def main():
    t, raw, mask, sigma, parts = prepare()
    sky, target, pixels = extract_pixels()
    compact, usable, scatter = residual(target, mask)
    diffuse, sky_ok, sky_sigma = residual(sky, mask, relative=False)
    flare, triggers = flare_flags(compact, usable, scatter)
    out = []
    geo = get_weights()
    for no, name in enumerate(LABELS):
        for half, blocks in zip(["early", "late"], parts):
            sl = full_range(blocks)
            p = geo[no, sl]
            for group in windows((p >= .1) & mask[sl]):
                ids = group + sl.start
                w = geo[no, ids]
                x = np.arange(max(0, ids[0]-90), min(len(t), ids[-1]+20))
                clean = x[usable[x]]
                if not len(clean):
                    continue
                strongest = clean[np.argmax(compact[clean])]
                mid = ids[np.argmax(w)]
                rec = dict(direction=name, segment=half, start=t[ids[0]], stop=t[ids[-1]],
                       max_probability_at=t[mid], samples=len(ids), weighted_min=w.sum()*DT*1440,
                       contribution=np.dot(np.clip(raw[ids], -CLIP*sigma, CLIP*sigma), w),
                       pdc_ppm=np.average(raw[ids], weights=w),
                       compact_ppm=np.average(compact[ids], weights=w),
                       sky_per_pixel=np.average(diffuse[ids], weights=w),
                       peak_bjd_offset=t[strongest],
                       peak_lead_min=(t[ids[0]]-t[strongest])*1440,
                       peak_percent=compact[strongest]/1e4,
                       weighted_veto_fraction=np.average(flare[ids], weights=w))
                out.append(rec)
    df = pd.DataFrame(out)
    df.to_csv("event_checks.csv", index=False, float_format="%.12g")
    leaders = df.loc[df.groupby(["direction", "segment"]).contribution.idxmax()].copy()
    check = [("d>c", "early"), ("d>b", "early"), ("d>e", "late"), ("b>c", "late")]
    snapshots = []
    stamps = []
    for label, h in check:
        event = leaders[(leaders.direction == label) & (leaders.segment == h)].iloc[0]
        ids = np.flatnonzero((t >= event.start-1.e-7) & (t <= event.stop+1.e-7) & usable)
        # Compare the central high-weight samples with a nearby baseline.
        p = geo[LABELS.index(label)]
        core = ids[p[ids] >= .50 * np.max(p[ids])]
        center = int(np.mean(ids))
        before = np.arange(center - 150, center - 70)
        before = before[usable[before]]
        if not len(before):
            before = np.arange(center + 70, center + 150)
            before = before[usable[before]]
        image = np.average(pixels[core], axis=0, weights=p[core]) - np.median(pixels[before], axis=0)
        stamps.append(image)
        snapshots.append(dict(direction=label, segment=h, first=event.start, last=event.stop,
                           focus=t[center], pdc_ppm=event.pdc_ppm, compact_ppm=event.compact_ppm,
                           sky_per_pixel=event.sky_per_pixel, increasing_pixels=int((image > 0).sum()),
                           peak_lead_min=event.peak_lead_min, peak_percent=event.peak_percent))
    report = pd.DataFrame(snapshots)
    report.to_csv("pixel_checks.csv", index=False, float_format="%.12g")
    np.savez_compressed(CACHE / "diagnostic_pixels.npz", compact=compact, usable=usable, scatter=scatter,
                        sky=diffuse, sky_ok=sky_ok, sky_sigma=sky_sigma,
                        flare=flare, triggers=triggers, images=np.array(stamps))
    print(report.round(3).to_string(index=False))
    print("Compact scatter ppm", round(scatter, 2), "flagged cadences", int((usable & flare).sum()),
          "flare trigger groups", len(windows(triggers, gap=92)))


if __name__ == "__main__":
    main()
