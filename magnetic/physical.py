"""Bandpass and energy checks. No fit to a cyclotron radiative transfer model."""
import json
import hashlib
import itertools
from astropy import constants as const
from astropy.io import fits
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from sample import ROOT, CACHE, download
from retrieve import F0

# Retain exact versions of the published photon responses and CALSPEC Vega.
WISE = "https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/"
VEGA = "https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits"
HASHES = [
    "60aebf5c193223f69061cd176d6309730c3210051fffad0dd6ad44475199ceaa",
    "6ade5b074dc7652e08c4de7767969126b7e48fdf4b6295bbf7f44e22d33ec1e9",
    "b0a86a7e86b07713cecfe9c853292d56f19da6c385de45f6265b676cc1330f2a",
    "8b22f32cc64d82aaf2fa3e7360cea220fc808c62823c5220b6c88b46c74bdb8b",
    "4ca190e312c8eefba40f068e5443fe2e1a01389dfac03cc73ecf938aa38a7f8c",
]


def resource(j):
    name = f"RSR-W{j}.txt" if j else "vega.fits"
    f = ROOT.parent / "infrared" / "data" / name
    if not f.exists():
        f = download(name, WISE + name if j else VEGA)
    assert hashlib.sha256(f.read_bytes()).hexdigest() == HASHES[j]
    return f


def filters():
    v = fits.getdata(resource(0), 1)
    result = {}
    for j in range(1,5):
        wave, response = np.loadtxt(resource(j), usecols=(0,1)).T
        w = wave*1e-6
        rv = np.interp(wave*1e4, v["WAVELENGTH"], v["FLUX"])*1e7
        # A detector counts photons. For fixed energy in a narrow line,
        # throughput is proportional to wavelength times photon response.
        through = w*response
        result[j] = (w, through, np.trapezoid(rv*through, w))
    return result


def line_test(bands):
    K = 1e6 * 2*np.pi*const.m_e.value*const.c.value / (100*const.e.si.value)
    B = np.arange(1., 18.001, .001)
    curves = {}
    for i, (w, response, vega) in bands.items():
        for k in range(1,9):
            curves[(i,k)] = np.interp(K/B/k, w*1e6, response/response.max(), left=0, right=0)
    rows = []
    for n3, n2 in itertools.combinations(range(1,9), 2):
        efficiency = np.minimum(curves[2,n2], curves[3,n3])
        for n4 in (0,1):
            if n4 and n3<=n4:
                continue
            both = np.minimum(efficiency, curves[4,n4]) if n4 else efficiency
            for cut in (.2,.5):
                keep = np.flatnonzero(both>=cut)
                if not len(keep):
                    continue
                for run in np.split(keep, np.where(np.diff(keep)>1)[0]+1):
                    idx = run[both[run].argmax()]
                    row = dict(n2=n2, n3=n3, n4=n4, min_response=cut, lo_MG=B[run[0]],
                               hi_MG=B[run[-1]], best_MG=B[idx], min_throughput=both[idx],
                               lambda2_um=K/B[idx]/n2, lambda3_um=K/B[idx]/n3,
                               lambda4_um=K/B[idx]/n4 if n4 else np.nan)
                    rows.append(row)
    pd.DataFrame(rows).to_csv(ROOT / "harmonic_windows.csv", index=False, float_format="%.8g")
    return K


def energy(bands, amps):
    d = 1000/61.4262448 * const.pc.value
    w = np.unique(np.concatenate([bands[j][0] for j in (2, 3)]))
    kernel = np.zeros_like(w)
    power = {}
    for j in (2,3):
        wav, response, ref = bands[j]
        kernel += np.interp(w, wav, response/response.max(), left=0, right=0)
        power[j] = 4*np.pi*d**2*ref*amps[j]/F0[j]/response.max()
    total = sum(power.values()) / kernel.max()
    rates = {}
    for mass, logg in ((.5, 7.87), (.6, 8.), (1.11, 8.8)):
        gm = mass*const.GM_sun.value
        r = np.sqrt(gm/(10**logg/100))
        rates[str(mass)] = total/(gm/r)*31557600/const.M_sun.value
    return dict(min_W2_W=power[2], min_W3_W=power[3], overlap_factor=kernel.max(),
                min_combined_W=total, percent_Mstar=100*total/(.008*const.L_sun.value),
                Xray_comparison=total/2.5e21, accretion_scale_Msun_per_year=rates)


def power_law(bands, amps):
    def ratio(alpha):
        # Shape only. Use F_lambda proportional to nu^alpha / lambda^2.
        f = {j: F0[j]*np.trapezoid((w/4.6e-6)**(-alpha)*resp/w**2, w)/ref
             for j, (w, resp, ref) in bands.items()}
        return np.array([0, f[1], f[2], f[3], f[4]]) / f[2]
    alpha = brentq(lambda a: ratio(a)[3]-amps[3]/amps[2], -3, 4)
    return dict(alpha=alpha, predicted_mJy=list((amps[2]*ratio(alpha))[1:]),
                flat_Fnu_mJy=list((amps[2]*ratio(0))[1:]))


def main():
    bands = filters()
    p = pd.read_csv(ROOT / "paired.csv")
    answers = dict(cyclotron_um_MG=line_test(bands))
    for name in ("LHS 1817", "AM Her"):
        r = p[p.name == name].iloc[0]
        amps = {2:r.amp2, 3:r.amp3}
        answers[name] = power_law(bands, amps)
        if name == "LHS 1817":
            answers["energy"] = energy(bands, amps)
    (ROOT / "physics.json").write_text(json.dumps(answers, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(answers, indent=2))


if __name__ == "__main__":
    main()
