# Flare amplitudes in TESS and Gaia

For a simultaneous, undiluted measurement, use **0.60 × RP** or **0.20 × G** as conservative screening estimates of the TESS fractional brightening. The G estimate assumes a smooth thermal excess. Both factors are heuristics. Exposure averaging, blending, extinction, structured stellar spectra and nonthermal emission can change the result.

| Minimum TESS / Gaia fractional excess | RP continuum added | RP hot patch | G continuum added | G hot patch |
|---|---:|---:|---:|---:|
| DR4 v3.5 | 0.9668 | 0.9659 | 0.2705 | 0.2704 |
| DR4 interim v3.4 | 0.9694 | 0.9685 | 0.2733 | 0.2732 |
| EDR3 / DR3 | 0.9553 | 0.9541 | 0.2722 | 0.2721 |

For each throughput S, integrate the Planck photon radiance Q(T) = ∫ S(λ) Bλ(T) λ/(hc) dλ in SI units. An additive flare gives a fractional excess proportional to Q(flare)/Q(star). A hot patch replaces equal photospheric area, so subtract one from this quotient in **each** band before taking their ratio. Area and photometric zero points cancel. A separate frequency integration agrees within six parts per million at six temperatures.

The 25 K grid covers stars at 2,500–7,000 K and flares at 5,000–25,000 K. The minima occur at 2,500 K with a 5,000 K flare for RP and a 25,000 K flare for G. An isolated Hα line gives TESS/RP of 0.714–0.740 in DR4 v3.5. Over 620–1,000 nm the smallest single-line ratio is 0.701 in DR4 v3.5 and 0.651 across all versions. This motivates rounding down to 0.60. The G estimate leaves about 26% margin below the thermal minimum. Hβ alone could brighten G with zero tabulated TESS response. RP also extends beyond the TESS red edge.

Run `python colours.py` with NumPy 2 and Requests. [The table](colours.csv) samples the calculation every 500 K for the star and 1,000 K for the flare. Empty patch cells would produce no brightening.

Responses come from [NASA TESS v2.0](https://heasarc.gsfc.nasa.gov/docs/tess/telescope_information.html), [ESA DR4](https://www.cosmos.esa.int/web/gaia/dr4-passbands) and [ESA EDR3](https://www.cosmos.esa.int/web/gaia/edr3-passbands). [Gaia DR4 calibration](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu5pho/cu5pho_sec_photProc/cu5pho_sssec_extPhotCal.html) specifies v3.5 for electron rates. Credits to ESA/Gaia DPAC and CU5/PhotPipe, [Evans et al. and Montegriffo et al. (2026)](https://www.cosmos.esa.int/web/gaia/dr4-papers) and [Riello et al. (2021)](https://www.aanda.org/articles/aa/pdf/2021/05/aa39587-20.pdf).
