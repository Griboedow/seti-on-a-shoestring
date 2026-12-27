# Did AllWISE miss a signal that repeated on a known orbital clock?

**All three once-per-orbit repeats passed the AllWISE variability cut.** One, V441 Cep, also passed when we excluded both eclipses. Its fitted peaks fall inside the excluded phase range. Only four of 19 binaries with low numeric flags had adequate measurements in both visits. Even doubling the injected signal recovered just 61% in those four. **The search cannot rule out missed signals.**

[Plan](plan.md) · [W3 predictions frozen before W2](https://github.com/Griboedow/seti-on-a-shoestring/commit/e9c6a6fb48f5c06739fb4258f371e5a3850faa7d) · [Repeat counts frozen before AllWISE](https://github.com/Griboedow/seti-on-a-shoestring/commit/eb2b9546c66c7b2d6de02d1d9f7982c3543c1ef1)

## Which stars could we test?

We used Gaia DR4 eclipse periods, then predicted the phase of a later WISE W2 maximum (4.6 µm) from a four-band WISE W3 visit (12 µm). We kept the period fixed and fitted one and two cycles per orbit together. A repeat required semiamplitudes of at least 5% and 3% respectively, each at least three radial errors, a phase difference ≤0.10 cycle of the harmonic and a positive projection in W2 after dropping any one scan. This reanalysis uses separate dates and bands on the **same spacecraft**. The combined catalog incorporates these observations. Its flags are a selection check, not an independent confirmation.

Of 27,204 [Gaia rows](optical.adql), 12,925 met the clock and motion cuts. The broad sky window left 6,246. Of 6,015 unique four-band matches, 183 had W3 variability flags of 8 or 9. We also took the brightest W3 detections in two [comparison groups](sample.csv). The 823 targets exclude LHS 1817 and our [previous sample](../../magnetic/sample.csv).

| Four-band selection | Targets | Both visits usable | Strong W3 fundamental with usable W2 | Fundamental repeats | Twice-per-orbit repeats |
|---|---:|---:|---:|---:|---:|
| W3 ≥8, primary | 183 | 80 | 6 | 3 | 68 |
| Other W2 ≥8 | 256 | 133 | 1 | 0 | 91 |
| Remaining bright targets | 384 | 200 | 7 | 0 | 26 |

In the primary group, 149 had adequate W3 phase coverage and precision. Eight had a strong fundamental. Six had a testable second visit. Of 4,096 random phase rotations, 21 produced at least three matches among the 80 usable pairs. That comparison tests phase alignment on known binary clocks. It gives no probability for an unusual origin. Outside the eclipse windows only 11 pairs remained usable. One matched, and 787 rotations matched at least one. [Counts](scores.csv) · [Individual fits](predictions.csv.gz)

## The three predictions that repeated

| Four-band WISE designation | W3 → W2 semiamplitude | Peak separation | Scans left outside eclipses, W3 / W2 | AllWISE flag |
|---|---:|---:|---:|---|
| J042831.32+475023.0 | 5.31% → 4.45% | 0.034 | 2 / 2 | `9980` |
| J024124.20+603311.7 | 7.15% → 7.27% | 0.032 | 4 / 3 | `9990` |
| J220036.62+750422.5 | 7.66% → 5.54% | 0.010 | 13 / 21 | `997n` |

The first two cannot support an outside-eclipse fit. The second also has a [halo warning](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html#cc_flags) in AllWISE W1 and W2. The last is **V441 Cep** (HIP 108646, Gaia 2280112959656306944). [Kruszewski & Semeniuk, Table 1](https://arxiv.org/abs/astro-ph/9912270) already list this Algol-type eclipsing binary at 1.64900 days. [VSX, V0441 Cep](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B%2Fvsx%2Fvsx&-c=330.152579+%2B75.072931&-c.rs=6&-out=Name%2CType%2CPeriod%2CEpoch%2COID) gives 1.649051 days. Gaia gives 1.649040 days. Neither the period nor the variability is new.

![V441 Cep W3 and W2 scan fluxes. Both fitted fundamental peaks are near Gaia's secondary eclipse.](phase.png)

Gray bands mark the Gaia eclipse masks including propagated errors. Open circles are excluded. Dashed curves show only the once-per-orbit component of the two-harmonic fit. Its **extrapolated** maxima at 0.814 and 0.811 coincide with the masked secondary eclipse at 0.810. The minima likewise fall near the primary eclipse at 0.318. W3 gives 6.59 ± 2.01% and W2 gives 3.006 ± 0.804%, barely above the W2 cutoff. Errors are radial fit errors scaled for excess scatter.

The four-band catalog has a single source within 4″. Accepted scan offsets stay below 0.27″, and both catalog contamination strings are `0000`. These checks cannot exclude unresolved light, correlated scan errors, inadequately masked eclipse wings or ordinary binary heating. There is no independent infrared instrument here and no missed fundamental repeat to take forward.

## What the flag cut actually removed

Following [IRSA](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html#var_flg), `n` means the data were inadequate to assign a digit. We kept any source with a digit ≥6 in any band. Among 183 primary targets, 161 passed, 19 had numeric scores but none above five, one had no digits and two lacked a unique match. Only eight of the 19 had four numeric scores. Just one of the four low-flag targets with usable pairs made a strong W3 prediction. Its W2 semiamplitude was 1.25%, 0.276 cycle away.

The ordinary binary control repeated twice per orbit in 68 of 69 testable strong W3 predictions in the primary group. All 68 passed the flag cut. Across both supplementary sets, **11 of 117** such repeats had low numeric scores, all with at least one `n`. Another had no digits. None of those twelve passed both outside-eclipse tests. Across all 185 twice-per-orbit repeats a W1-only cut retained 165, with 17 low W1 digits and three missing. Only one twice-per-orbit repeat passed both mask and isolation checks, with AllWISE `999n`. These brightness-selected groups do not measure catalog completeness. [Flag audit](audit.csv) · [Matches](flags.csv)

## How much could we miss?

We added sinusoids at 32 shared phases per usable pair, retaining the actual eclipses and noise. The entries count successful once-per-orbit tests. The phases of a given pair are repeated trials on the same data.

| Primary group | Pairs | +11% W3, +6% W2 | +22% W3, +12% W2 |
|---|---:|---:|---:|
| Both visits usable | 80 | 1,526 / 2,560 (60%) | 2,193 / 2,560 (86%) |
| Low numeric AllWISE flags only | 4 | 57 / 128 (45%) | 78 / 128 (61%) |
| Outside eclipses, both usable | 11 | 194 / 352 (55%) | 294 / 352 (84%) |
| Outside eclipses and low flags | 1 | 0 / 32 | 0 / 32 |

Reversing W2 gave zero primary fundamental passes at either strength. Zero addition reproduced the original three repeats at all 32 phases. Only the doubled signals in the pooled rows cleared our 80% recovery threshold. The twice-per-orbit control already contains strong real signals. Even reversed nominal additions passed 658 of 2,560 times, above our 10% limit. [Injections](injections.csv) · [By flag](flag_power.csv) · [Per target](trials.csv.gz)

## Reproduce

From this directory with the repository environment active, run `OPENBLAS_NUM_THREADS=1 python verify.py`. The independent check reads the archived cones, checks both digests, reconstructs the scans and masks, solves by least squares with explicit scan deletions and recomputes all 154,560 injection outcomes by linearity. It also checks phase rotations and both flag cuts.

Rebuild in a clean copy using Python 3.12.14, NumPy 2.4.4, pandas 3.1.2, Astropy 8.0.3 and Matplotlib 3.11.2. The archived tables suffice offline.

```sh
export OPENBLAS_NUM_THREADS=1
python select_stars.py
python measure.py train
python freeze.py forecast
python measure.py test
python compare.py
python freeze.py validation
python audit.py
python plot.py
python verify.py
```

[Archive retrieval](archive.py) uses ESA Gaia TAP and IRSA TAP. To refresh, use `python archive.py optical catalog` before selection, then `python archive.py train`, `python archive.py test` and `python archive.py merged` immediately before the corresponding measurements or audit. Service or serialization changes may invalidate the preserved digests. The analysis retains signed fluxes and combines duplicate frames per scan. Of 16,772 W3 and 10,397 W2 exposure rows, quality cuts kept 13,640 and 7,502, forming [12,582 W3 scans](train_scans.csv.gz) and [6,933 W2 scans](test_scans.csv.gz). Fits use only the first visit per release.

[Five searches](../README.md) · [All results](../../RESULTS.md)
