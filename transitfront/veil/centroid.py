"""Look for motion of the KIC 8633785 centroid during the infrared fade."""
import numpy as np
import pandas as pd
from astropy.time import Time

from archive import FMT, ROOT
import raw


def centers(frame, ra, dec, strict=False):
    keep = (frame.cc_flags.str[1] == '0') & (frame.moon_masked.str[1] == '0')
    keep &= np.isfinite(frame.w2mpro) & (frame.w2sigmpro > 0) & (frame.w2rchi2 < 3)
    keep &= (frame.sso_flg == 0) & (frame.qual_frame > 0)
    if strict:
        keep &= frame.cc_flags.str[0] != 'h'
    pos = []
    for _, group in frame.groupby((frame.mjd.diff() >= 60).cumsum()):
        g = group[keep.loc[group.index]]
        if len(g) < 3:
            continue
        east = (g.ra.median()-ra)*3600000*np.cos(np.radians(dec))
        north = (g.dec.median()-dec)*3600000
        pos.append([g.mjd.median(), east, north])
    return np.array(pos)


def visits(stars, strict):
    positions = [centers(frame, ra, dec, strict) for frame, ra, dec in stars]
    shared, mjd = [], []
    for when in positions[0][:, 0]:
        selected = [s[abs(s[:, 0]-when) <= 30.] for s in positions]
        if all(len(x) == 1 for x in selected):
            shared.append([x[0, 1:] for x in selected])
            mjd.append(when)
    mjd = np.array(mjd)
    groups = Time(mjd, format='mjd').datetime
    spring = np.array([t.timetuple().tm_yday <= 183 for t in groups])
    values = np.asarray(shared)
    return [(mjd[idx], values[idx]) for idx in (spring, ~spring)]


def estimates(t, values, correct=True):
    event = ((t >= 58300) & (t <= 59250)).astype(float)
    design = np.column_stack([np.ones_like(t), t-t.mean()])
    proj = np.eye(len(t))-design @ np.linalg.pinv(design)
    x = proj @ event
    if len(t) < 4 or x @ x < .05:
        raise ValueError('Insufficient eclipse coverage')
    x /= x @ x
    residual = np.einsum('ij,jmr->imr', proj, values)
    if correct:
        reference = np.stack([np.median(np.delete(residual, j, axis=1), axis=1)
                              for j in range(values.shape[1])], axis=1)
        residual -= reference
    shifts = np.stack([np.roll(residual, k, axis=0) for k in range(len(t))])
    return np.einsum('i,kijr->kjr', x, shifts)


def scores(first, second):
    a, b = first[:, None], second[None, :]
    # min(|a|,|b|)*cos(theta) = a dot b / max(|a|, |b|).
    dist = np.maximum(np.linalg.norm(a, axis=-1), np.linalg.norm(b, axis=-1))
    return np.sum(a*b, axis=-1)/np.maximum(dist, 1e-14)


def assess(parts, correct=True):
    x, y = (estimates(time, pos, correct) for time, pos in parts)
    output = scores(x, y)
    raw_score = output[0, 0]
    ranks = np.mean(output >= raw_score-1.e-10, axis=(0, 1))
    passed = ranks[0] <= .01 and raw_score[0] > max(raw_score[1:])
    return x[0], y[0], raw_score, ranks, passed


def main():
    raw.use(raw.FIRST)
    all_stars = [(raw.visit(), raw.RA, raw.DEC)]
    all_stars += [(raw.visit(s.Index+1, s.ra, s.dec), s.ra, s.dec) for s in raw.field().itertuples()]
    info, sensitivity = [], []
    for strict, correct in [(False, True), (False, False), (True, True)]:
        parts = visits(all_stars, strict)
        x, y, score, ranks, passed = assess(parts, correct)
        nt = [len(t) for t, _ in parts]
        print('strict', strict, 'correct', correct, nt, 'shifts', x[0], y[0],
              'score', score[0], 'rank', ranks[0], 'passed', passed)
        for k in range(len(score)):
            info.append(dict(star=k, strict=strict, corrected=correct, spring=nt[0], autumn=nt[1],
                             east1=x[k, 0], north1=x[k, 1], east2=y[k, 0], north2=y[k, 1],
                             score=score[k], rank=ranks[k]))
        if strict or not correct:
            continue
        for distance in (.3, 1., 3.):
            step = 1000.*distance*.5*(10.**(.4*.08)-1)
            success = []
            for theta in 2*np.pi*np.arange(16)/16.:
                moved = []
                for t, pos in parts:
                    event = (t >= 58300) & (t <= 59250)
                    z = pos.copy()
                    z[event, 0] += step*np.array([np.cos(theta), np.sin(theta)])
                    moved.append((t, z))
                success.append(assess(moved)[-1])
            sensitivity.append(dict(arcsec=distance, step_mas=step, directions=16, recovered=sum(success)))
    result = pd.DataFrame(sensitivity)
    print(result.to_string(index=False))
    result.to_csv(ROOT/'motion.csv', index=False, float_format=FMT)
    pd.DataFrame(info).to_csv(ROOT/'centroid.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
