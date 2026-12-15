"""Carrier acquisition, calibration, frozen projection and delayed forecasts."""
import numpy as np
from scipy.fft import fft, fftfreq
from scipy.optimize import minimize

from archive import V, H, FS, DT, STEP, CHANNELS, data

TONES = np.arange(-16, 17)
LAGS = (1, 2, 4, 8, 16, 32, 64)


def acquire():
    peaks = []
    for c in CHANNELS:
        z = data(V, range(2), c)
        f = fftfreq(len(z), 1/FS)
        p = abs(fft(z, axis=0))**2
        total = p.sum(axis=1)
        ix = np.where((abs(f)>100) & (abs(f)<.47*FS), total, 0).argmax()
        peaks.append(dict(channel=c, hz=float(f[ix]), pol=int(p[ix].argmax()),
                          peak_over_mean=float(total[ix]/total.mean()), power=float(total[ix])))
    return peaks, max(peaks, key=lambda x:x["power"])


def mix(samples, start, hz):
    n = len(samples)//STEP
    out = np.empty(n, complex)
    for i, z in enumerate(samples[:n*STEP].reshape(n,STEP)):
        times = ((i+start)*STEP + np.arange(STEP))/FS
        out[i] = np.mean(z*np.exp(-2j*np.pi*hz*times))
    return out


def cal(peak):
    z = data(V, range(16), peak["channel"])[:, peak["pol"]]
    y = mix(z, 0, peak["hz"])
    t = (np.arange(len(y))+.5)*DT-.5/FS
    mid = t.mean()
    u = t-mid

    def mean(params):
        df, drift = params
        return np.mean(y*np.exp(-2j*np.pi*(df*u+.5*drift*u*u)))

    grid = ((f,d) for f in np.arange(-4,4.01,.1) for d in np.arange(-3,3.01,.1))
    start = max(grid, key=lambda p:abs(mean(p)))
    fit = minimize(lambda p:-abs(mean(p)), start, method="Nelder-Mead",
                   bounds=[(-4,4),(-3,3)], tol=1e-10)
    assert fit.success
    df, drift = fit.x
    return dict(channel=peak["channel"], pol=peak["pol"], anchor_s=float(mid),
                hz_at_anchor=float(peak["hz"]+df), drift_hz_s=float(drift),
                phase_rad=float(np.angle(mean(fit.x))), cal_steps=len(y),
                seconds_per_step=DT)


def project(x, start, fit):
    # The FFT of each mixed step gives all reference tones in one pass.
    out = []
    for i, z in enumerate(x[:len(x)//STEP*STEP].reshape(-1,STEP)):
        t = ((i+start)*STEP+np.arange(STEP))/FS
        u = t-fit["anchor_s"]
        phase = fit["hz_at_anchor"]*u+.5*fit["drift_hz_s"]*u*u
        # The acquisition oscillator used time zero at sample 0, not at the anchor.
        phase += fit["acquisition_hz"]*fit["anchor_s"]+fit["phase_rad"]/(2*np.pi)
        out.append(fft(z*np.exp(-2j*np.pi*phase))[(16*TONES)%STEP]/STEP)
    return np.array(out)


def summaries(source, z):
    r = z[:,16]
    noise = np.delete(z,16,axis=1)
    bg = float(np.mean(abs(noise)**2))
    general = dict(source=source, steps=len(z), seconds=len(z)*DT,
                   rms_ref=float(np.sqrt(bg)), power_ratio=float(np.mean(abs(r)**2)/bg),
                   coherent_ratio=float(abs(r.mean())**2/bg),
                   phase_concentration=float(abs(np.exp(1j*np.angle(r)).mean())),
                   mean_angle_rad=float(np.angle(np.exp(1j*np.angle(r)).mean())))
    rows = []
    for lag in (0,*LAGS):
        if lag >= len(z):
            continue
        d = np.angle(z if lag == 0 else z[lag:]*z[:-lag].conj())
        scores = np.cos(d).mean(axis=0)
        refs = np.delete(scores,16)
        rows.append(dict(source=source, lag=lag, pairs=len(d), seconds=lag*DT,
                         cosine=float(scores[16]), rms_rad=float(np.sqrt(np.mean(d[:,16]**2))),
                         median_ref=float(np.median(refs)), max_ref=float(refs.max())))
    signs = np.random.default_rng(57386).permutation(np.tile([-1,1],len(r)//4))
    a, b = r[::2], r[1::2]
    altered = b*signs
    assert np.array_equal(abs(altered)**2,abs(b)**2)
    decisions = np.where((a.conj()*altered).real>=0,1,-1)
    general.update(challenges=len(a), hits=int((decisions==signs).sum()),
                   power_guess=int((signs==1).sum()), power_changes=int((abs(altered)!=abs(b)).sum()))
    return general, rows
