# Do four single Gaia dips repeat?

**Two of four blind timing predictions passed every timing cut.** A third correctly predicted both measured minima but missed our phase-rank threshold. The fourth missed both Gaia and the reserved test. It required a [different search](../south/findings.md) that used the original Gaia time.

![Four light curves centered on the predictions. Two meet the timing test, one misses the rank cut, and the 67-day prediction fails.](reserved.png)

## One fit per star before opening the test sectors

The [initial measurements](../sky/findings.md) picked four stars on the basis of their Gaia detector sequences. We excluded the whole sector containing each Gaia event. We used 36,359 measurements in 32 other TESS cutouts to fit repeated losses and gains. We [fixed the predictions](locked.csv) before using 14,479 measurements from the 12 reserved cutouts. These are counts before the rolling baseline and edge cuts. The [ground analysis](../ground/findings.md) was kept separate.

| TIC | Period, days | Width | Gaia minus nearest prediction | Reserved support | Shifts at least as strong | Result |
|---|---:|---:|---:|---:|---:|---|
| 150322222 | 21.49856 | 3 h | +0.70 h | 3/3 | 2/968 | Pass |
| 229944268 | 22.46138 | 3 h | −0.92 h | 3/3 | 2/1,000 | Pass |
| 256299188 | 40.97191 | 8 h | +1.97 h | 2/2 | 8/592 | Misses 1% |
| 375033106 | 67.00877 | 5 h | −569.11 h | 0/1 | Only 164 eligible | Fail |

The [rule](clocks.md) required two or more conjunctions supported by both apertures, a combined score of at least five and a rank strictly inside 1% of at least 500 supported phases. All three fitted positive-flux controls failed. No brightening fit met the training cuts on TIC 256299188. Adjacent shifts overlap and zero shift is included. These are descriptive timing ranks. They do not measure the probability of a chance detection across the original search.

The eight supported [difference images](imaging.csv) placed the lost light within 0.336 pixel of the coordinate. The sector 13 conjunction at BTJD 1660.51 has only two samples after the timing cuts. Its direct image comparison uses all six quality-zero exposures. A small offset is informative when the missing light is significant. The failed sector 13 prediction for TIC 375033106 had essentially zero deficit.

## What was already known?

* **150322222** had too little data after the original exposure to test the [simultaneous dip](../sky/findings.md). [Roth et al.](https://doi.org/10.3847/1538-4365/ae5b6c) list a 10.7519-day candidate in T16. Twice this period agrees with the fit within the reported errors. The published epoch belongs to a different phase. [The alias and nearby source check](southern.md) compares individual cycles and a second catalog entry just 11.6″ away. The catalog detection takes precedence. The timing alone cannot determine a host or confirm a planet.
* **229944268** also has an independent [ZTF estimate](../ground/findings.md) of 22.46261 days and a [predicted second minimum](../secondary/findings.md). Ordinary eclipses account for the observations. No claim of priority follows from incomplete catalog matches.
* **256299188** is [EMONT V54499](https://doi.org/10.5281/zenodo.24886983) with a 40.96580-day primary. The rank miss demonstrates how a broad primary can give several equally good shifted predictions. We retained the original failure.
* **375033106** has a neighbor of comparable brightness within one pixel. [Conditioning on the known dip](../south/findings.md) later yielded a 63.35-day prediction which was tested using other seasons. The 67-day failure stays in the table.

## Reproduce

[Plan](plan.md) · [Sector split](sectors.csv) · [Training apertures](train.csv.gz) · [Fits](peaks.csv) · [Reserved apertures](test.csv.gz) · [Event scores](conjunctions.csv) · [Phase ranks](validation.csv) · [Image stamps](pixels.npz)

```sh
python isolated/repeat/verify.py
python isolated/repeat/test.py
python isolated/repeat/imaging.py
python isolated/repeat/plot.py
```

The [verifier](verify.py) reconstructs the running medians, masks, support and all 7,000 shifts with a separate implementation. Add `--zips` to check the FITS hashes for [training](train_files.csv) and [validation](test_files.csv). With [the archive dependencies](../sky/methods.md) use `targets.py`, `download.py --all`, `series.py` and `series.py --test` from this folder to rebuild the measurements. Use `imaging.py --extract` to regenerate the stamps. To repeat the period search, run `clocks.py` in a working copy and compare the results to the [frozen fits](https://github.com/Griboedow/seti-on-a-shoestring/commit/ae6e3b5). Times in the two aperture tables are BJD TDB minus 2457000.

[Overview](../README.md)
