# Timing and photometry checks

The [retained trials](findings.md) occupy 23 nights in TESS sectors 56–57. At most 55 use disjoint pairs of ground exposures. The central and swapped windows were usable in 4,171 trials before requiring all 41 offsets. Jittering simulated pulse centres by ±45 s still covers each full ground exposure. Recovery counts exclude the later scan-rank and nomination cuts.

[Other stars on the same CCD](audit.csv) gave median changes of +0.11% and +0.16% for the top pair. The two instruments' timing corrections differed by <0.83 s in 1,153 comparisons. All 489 stars with TIC temperatures were cooler than 4,000 K. Sixteen nominees produced 53 other positive episodes over 595.6 star-days.

We used the [SNAD DR24 mirror](https://db.ztf.snad.space/api/v3/help) after IRSA timeouts. Its count of good epochs matched [IRSA](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_pipelines_deliverables.pdf#page=120) for 20 targets and 143 [controls](controls.csv). Three direct comparisons matched 1,334 good rows within 1 s and 0.000001 mag and excluded all 80 flagged rows. The mirror uses heliocentric MJD. All 18 corrected times agreed within 0.42 s.

[Four missing associations](secondary.csv) were consistent with proper motion. Individual image catalogues recovered all four stars within 0.70σ of their baselines. One flagged exposure and one short baseline remained unusable.

## Reproduce

Use Python with NumPy, pandas, SciPy, Astropy, requests and Matplotlib in this directory. The [SPOC two-minute products](https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_56_lc.sh) total about 1.16 GB. Each script downloads serially and caches in `scratch/`.

```text
python geometry.py
python -m unittest -v
python acquire.py
python tess.py
python audit.py
python frames.py
python mirror.py
python mirror.py --compare
python secondary.py
python plot.py
```

`--compare` is an optional audit requiring the original IRSA service. The supplied geometry lets you skip `geometry.py` if you omit `secondary.py` and the plot, which need cached TIC rows. `ground.py` contains the native adapter and the shared photometry calculations.
