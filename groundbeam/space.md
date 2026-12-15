# Spacecraft bracket

`space.measure(r)` accepts a row with `TIC`, `sector` and `btjd`. The latter
is the barycentric midpoint in TDB days from JD 2457000. Supply sectors 1–69.
The [SPOC two-minute light curve](https://archive.stsci.edu/missions-and-data/tess/data-products)
is cached as `scratch/space/<file>`. The output gives its URL and SHA-256.
`tpf_url` is the corresponding pixel file location inferred from its name.

Use rows with `status=ok`. Of the four consecutive samples numbered 0–3,
1 and 2 bracket all 30 seconds. The nearest three are centred on `nearest`.
All four require zero quality flags, valid fluxes, positive errors and
120 ± 3 seconds between successive timestamps. Require CROWDSAP ≥ 0.8.
Times are BTJD. Fluxes and errors (`sap1`, `esap1`, `pdc1`, `epdc1`, etc.)
are electrons per second.

Each series needs at least 60 clean points per flank, 1–6 hours from the
midpoint. Remove each flank's own median before pooling residuals to estimate
1.4826 × MAD. From each bracketing flux subtract twice the larger of that
scatter and its reported error. Divide by the higher flank median and subtract
one. The smallest of the four estimates is `lower`, before any colour scaling.
It can be negative. Both series use the same photons. Short-lived structure
within a TESS average can invalidate the inferred floor.

Run `python test_space.py` for offline tests with synthetic FITS files.
