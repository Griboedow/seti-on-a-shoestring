"""Measure masked and unmasked parts of a putative pulse on Kepler DR25 stamps."""
import hashlib
import numpy as np
from astropy.io import fits

from acquire import path

DT = .02043359821692
PHASES = (.125, .325, .675, .875)


def unit(x):
    return x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1e-20)


def dot(a, b):
    return (a*b).sum(axis=-1)


def measure(clean, removed, template, noise):
    """clean already includes compensation for the expected dip, where applicable."""
    t = template / noise
    norm = np.linalg.norm(t, axis=1)
    w = unit(t)
    signal = (clean+removed) / noise
    corrected = dot(clean/noise, w)
    score = dot(signal, w)
    hit = removed > 0
    share = dot(w**2, hit).clip(0, 1)
    core = dot(signal*w, hit)
    wing = score - core
    weak = np.minimum(core/np.sqrt(share.clip(1e-15)),
                      wing/np.sqrt((1-share).clip(1e-15)))
    scale = norm.clip(1e-15)
    core_amp = core / share.clip(1e-15)
    wing_amp = wing / (1-share).clip(1e-15)
    cosine = dot(unit(signal), w)
    removed_fraction = (score-corrected)/score.clip(1e-15)
    power = (score >= 8) & (removed_fraction >= .25)
    split = power & (share >= .10) & (share <= .90) & (weak >= 3)
    consistent = split & (core_amp <= 2*wing_amp) & (wing_amp <= 2*core_amp)
    good = consistent & (cosine >= .90)
    return dict(score=score, cleaned=corrected, share=share, weak=weak,
                amplitude=score/scale, corrected_amplitude=corrected/scale,
                cosine=cosine, power=power, split=split, consistent=consistent, good=good)


def outside(cadence, flux, valid, distance, duration):
    """Use a relative cadence index so that gaps cannot turn into neighbors."""
    candidates = np.flatnonzero(valid & (distance > duration))
    rows = []
    for sign in (-1, 1):
        wanted = cadence[candidates, None] + sign*np.arange(1, 5)
        ids = np.searchsorted(cadence, wanted).clip(max=len(cadence)-1)
        use = (cadence[ids] == wanted) & valid[ids] & (distance[ids] > .7*duration)
        rows.append((ids, use))
    ok = rows[0][1].sum(axis=1) >= 3
    ok &= rows[1][1].sum(axis=1) >= 3
    idx = candidates[ok]
    means = [np.nanmedian(np.where(use[ok,:,None], flux[ids[ok]], np.nan), axis=1)
             for ids, use in rows]
    return idx, (means[0] + means[1]) / 2


def transit_images(valid, orbit, phase_days, duration, flux):
    centers, images, baselines = [], [], []
    for n in np.unique(orbit[valid & (abs(phase_days) <= .20*duration)]):
        on = valid & (orbit == n)
        a = phase_days / duration
        left = on & (a >= -1.6) & (a <= -.8)
        right = on & (a >= .8) & (a <= 1.6)
        if min(left.sum(), right.sum()) < 2:
            continue
        baseline = (np.median(flux[left], axis=0)+np.median(flux[right], axis=0))/2
        core = np.flatnonzero(on & (abs(a) <= .20))
        centers.append(core[np.argmin(abs(a[core]))])
        images.append(baseline-flux[core].mean(axis=0))
        baselines.append(baseline)
    return np.array(centers, dtype=int), np.array(images), np.array(baselines)


def closest(idx, t, epoch, period, fraction, tolerance):
    turns = (t[idx] - epoch)/period - fraction
    n = np.rint(turns).astype(int)
    gap = abs(turns - n)*period
    order = np.lexsort((gap, n))
    choice = order[np.r_[True, np.diff(n[order]) != 0]]
    return choice[gap[choice] <= tolerance]


def read(host, info):
    kic, q = int(host.kepid), int(info.quarter)
    file = path(kic, q)
    if hashlib.sha256(file.read_bytes()).hexdigest() != info.sha256:
        raise ValueError(f'Pixel file changed: {file}')
    row = dict(kepid=kic, quarter=q, channel=int(info.channel))
    with fits.open(file) as h:
        assert int(h[0].header['KEPLERID']) == kic and h[0].header['QUARTER'] == q
        mask = (h[2].data & 2) != 0
        row.update(pixels=int(mask.sum()), crowd=float(h[1].header.get('CROWDSAP', np.nan)))
        if mask.sum() < 4 or not row['crowd'] >= .8:
            return dict(row, status='aperture'), None
        a = h[1].data
        t, cadence, quality = a['TIME'].astype(float), a['CADENCENO'].astype(int), a['QUALITY'].astype(int)
        flux, err, removed = (a[k][:, mask].astype(float) for k in ('FLUX', 'FLUX_ERR', 'COSMIC_RAYS'))
        removed = np.nan_to_num(removed)
    assert np.all(np.diff(cadence) > 0)
    valid = np.isfinite(t) & ((quality & ~(128 | 16 | 2048)) == 0)
    valid &= np.all(np.isfinite(flux) & np.isfinite(err) & (err > 0), axis=1)
    period, epoch, duration = host.koi_period, host.koi_time0bk, host.koi_duration/24
    u = np.where(valid, (t - epoch)/period, 0)
    orbit = np.rint(u).astype(int)
    delta = (u-orbit)*period
    row.update(valid=int(valid.sum()), total=len(t))
    idx, baseline = outside(cadence, flux, valid, abs(delta), duration)
    if len(idx) < 500:
        return dict(row, status='coverage'), None
    diff = flux[idx] - baseline
    noise = np.maximum(1.4826*np.median(abs(diff-np.median(diff, axis=0)), axis=0),
                       np.median(err[idx], axis=0))
    central, drops, base = transit_images(valid, orbit, delta, duration, flux)
    parity = orbit[central] % 2
    ne, no = np.bincount(parity, minlength=2)
    row.update(even=ne, odd=no)
    if min(ne, no) < 3:
        return dict(row, status='transits'), None
    temp = np.array([np.median(drops[parity == p], axis=0) for p in (0, 1)])
    fit = temp.sum(axis=1)/np.linalg.norm(noise)
    cosine = unit(temp[0]) @ unit(temp[1])
    row.update(similarity=cosine, depth_snr=fit.min())
    if cosine < .8 or min(fit) < 5:
        return dict(row, status='template'), None
    temp = np.maximum(temp, 0)
    source = np.maximum(np.median(flux[idx], axis=0), 0)
    if source.sum() <= 0:
        return dict(row, status='light'), None
    row.update(status='ok', flux=source.sum(), depth=temp.sum(axis=1).mean()/source.sum())
    # Outside phases use nearest transit number. Each central event uses the other parity.
    payload = dict(t=t, cadence=cadence, quality=quality, removed=removed, source=source,
                   orbit=orbit, templates=temp, noise=noise, outside=idx, diff=diff,
                   central=central, transit=flux[central]-base, duration=duration,
                   period=period, epoch=epoch)
    return row, payload
