# Thermal flare amplitudes in ZTF and TESS

**0.60 times the TESS fractional brightening** is conservative in both ZTF bands for these blackbodies. The table gives minimum **ZTF / TESS** ratios on a 25 K grid. Flares at 5,000–25,000 K must be hotter than their 2,500–7,000 K stars.

| Temperatures | g added | g patch | r added | r patch |
|---|---:|---:|---:|---:|
| Full grid | 1.0051 | 1.4900 | 1.0015 | 1.1448 |
| Star ≤4,000 K, flare ≥7,000 K | 3.1035 | 3.4056 | 1.4418 | 1.5052 |

For the cooler stars and hotter flares, retaining a 40% margin gives screening factors of **1.80 in g** and **0.85 in r** after rounding down. Exposure timing, blending, atmospheric transmission, stellar absorption and line emission can change observed ratios.

Integrate photon radiance Q = ∫ S(λ) Bλ(T) λ/(hc) dλ. Divide Q(flare) by Q(star) in each band. For a patch replacing stellar surface, subtract one in each band before comparing. The script bounds the logarithmic slope of Q between grid points. Both ZTF rates grow faster fractionally than TESS throughout, so the additive ratio approaches one as temperatures converge. Replacement increases the ratio.

Run [colours.py](colours.py) for the [sampled table](colours.csv). The [SVO g](https://svo2.cab.inta-csic.es/theory/fps/index.php?id=Palomar/ZTF.g) and [r](https://svo2.cab.inta-csic.es/theory/fps/index.php?id=Palomar/ZTF.r) curves include CCD efficiency. [NASA TESS v2.0](https://heasarc.gsfc.nasa.gov/docs/tess/telescope_information.html) and both ZTF curves pass the [frequency integration check](../parallax/colours.py). We acknowledge the SVO Filter Profile Service, grant PID2023-146210NB-I00.
