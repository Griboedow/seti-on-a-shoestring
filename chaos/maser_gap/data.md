# Record, physics and reproducibility

## One source and two stations

The [European VLBI Network archive at JIVE](https://archive.jive.nl/exp/EA035C_060607/) distributes the [FITS-IDI data](https://archive.jive.nl/exp/EA035C_060607/fits/) from experiment EA035C, an eight-station W75N observation on 7–8 June 2006. The EVN is a joint facility of European, Chinese, South African and other radio astronomy institutes funded by their national research councils. We used the first three parts of the 1665 MHz correlation pass, first receptor products from the same stations and then cross-station products from the same integrations. No decoding of voltage streams or absolute phase calibration enters the experiment.

[Alakoz et al.](https://doi.org/10.1017/S1743921307012926) found strongly linearly polarized flare components in this line. Their peak of about 1,000 Jy came from the multi-epoch record. We do not assign that flux to these observations. [Slysh et al.](https://academic.oup.com/mnras/article/404/3/1121/1048617) used the June epoch for maser structure and proper motion. Our question concerns phase stability on the 4 s correlator cadence. An externally controlled rotation would have to act on a substantial fraction of the unresolved polarized component for the duration of a slot. The mechanism would also need a suitable oscillator, timing and one opportunity to intervene. Nothing in the data shows that any of these conditions were deliberately provided.

We consulted the [correlator notes](https://archive.jive.nl/exp/EA035C_060607/standplots/ea035c.piletter), [calibration file](https://archive.jive.nl/exp/EA035C_060607/pipe/ea035c_1.antab.gz), [station flags](https://archive.jive.nl/exp/EA035C_060607/pipe/ea035c_1.uvflg), [scan log](https://archive.jive.nl/exp/EA035C_060607/pipe/ea035c_1.SCAN) and [pipeline limitations](https://archive.jive.nl/exp/EA035C_060607/pipe/ea035c_1.comment). These motivate using JB and WB. For example, Effelsberg's receiver warmed later in the experiment. The continuum pipeline found few fringe solutions on W75N. We use its scan times as a guide only. Pipeline visibility row numbers disagree with the raw parts. All offsets here use physical rows with source and time checks.

## Frequencies and support

The upper sideband starts at 1,665,260,000 Hz with 512 channels spaced by 976.5625 Hz. The [pilot](feature.json) selected 326, at 1,665,578,359.375 Hz, from the common normalized RL amplitude on 32 disjoint reads. Coherent ratios were 0.892 at JB and 0.850 at WB. These ratios use uncalibrated products. They are not sky polarization fractions.

For an approximate Doppler check take [1665.40184 MHz](../masers/voltage.py) and the phase center (309.652011875°, +42.626188417°). Near the pilot, barycentric corrections at the two sites are about +15.31 km/s. Adding the projection of a 20 km/s solar motion toward (270°, 30°) gives about +31.9 km/s. A nominal zero-LSR-velocity component would be near index 327. The change to C is about −0.18 to −0.21 km/s, about one bin down. We made a common three-channel aperture with no refitting, centered at 326 for A and B, 325 thereafter. This approximation gives no velocity or location for an individual spot.

Each exported sample uses the mean complex product over those three bins. The retained .npz arrays have axes time, station, aperture and product (RR, LL, RL, LR). The pilot stores all 45 overlapping choices. The science records keep 13 apertures, the line plus 12 comparisons, with their centers and flags. Times are UTC seconds since 7 June 00:00. Adjacent spectral bins need not be statistically independent. In A–F the RMS line RL exceeded the comparison RMS by factors 251–544. Receiver noise, source self-noise, instrumental leakage and real angle changes still enter the three-read residuals. The ratios cannot substitute for measured phase errors.

## Handedness and precision

On the same-station baselines, the two nominal RL and LR columns are essentially copies. On the line their relative RMS difference is less than 10⁻⁷. The [ideal circular-feed relations](https://www.aips.nrao.edu/CookHTML/CookBookap10.html) would instead give conjugates. Only the single RL column entered our receiver. We have no established explanation for the duplicate orientation.

The [audit plan](orientation.md) compares that one column to a proxy for each station constructed from the **JB–WB interferometric baseline**. For the circular visibility matrix V, sum the off-diagonal entries (row R, column L) of V V† and V† V over the aperture, respectively. These products remove a common fringe per channel. If one compact polarized component dominates, the two angles should estimate the two instrumental relative phases. They share the original data and can still be biased by interference, leakage, propagation, mixing or source structure.

[In A–C](orientation.csv), the literal interpretation failed at both stations. The RMS errors were 13–154° against RL and 0.32–0.55° against its conjugate. For [D–F](repeat_orientation.csv) the predicted conjugate convention agreed within 0.276–0.398° RMS while the direct errors were 143–173°. The `passed` column in each orientation table tests the original **literal** convention. The `orientation` flags in [the follow-up](repeat_checks.json) test the corrected prediction. The difference between three-read residuals after that correction is [0.76–1.21° RMS on D–F](precision.csv), comparable to the 1.40625° response being modeled. That last descriptive comparison used matrix multiplication and no additional threshold. It limits conclusions about fine changes at the source.

We use the conjugate in D–F. Reversing both phase conventions leaves every paired total unchanged by exchanging signs. This does not fix celestial handedness. A 0.3515625° command in relative phase would be 0.17578125° in ideal sky position angle. A real feed can distort this mapping. We simulate a command on the measured polarization, including the measured disturbance, with no internal oscillator noise. For participating fraction f and final phase shift α we replace the output shift with `arg(1 − f + f exp(iα))`. The two components are assumed parallel before rotation. Relative gains, an unpolarized contribution and time-dependent leakage require a fuller model.

## Why the fine search fails

For an input δ = π/N the residual shifts by ±4π/N. Thus the first concentration statistic `−mean cos(NR/4)` becomes `mean cos(NR/4)` on injection, independent of the signs. The threshold is 0.35. After the small shared injection Westerbork reaches only 0.100, 0.196 and 0.196 in D, E and F. Correctly reading a sign with known zero, input scale and controlled response requires less precision than recognizing two narrow concentrations. In the native data the signs agreed on 15, 19 and 16 of 32 packets. The [first search](sky.csv), [second search](repeat_sky.csv) and all their fixed comparison tracks failed. Changing a command on one receiver was enough to destroy coincidence. A common rotation before the signals separate can still imitate it.

## Reproduce

Use `python -B verify.py` offline with NumPy. It checks all table entries and local hashes, reconstructs the scheduled exposures and uses independently advanced oscillators, complex phasor products and synthetic visibility matrices. The time and source audit examines every row. The three-read statistics and masks are recomputed after setting all third measurements to NaN and their flags to invalid. The alternate four-read receiver can use the original samples separately.

To restore the raw cache with Requests and Astropy and verify the whole chain, run from this directory in a checkout with the included reductions and locks.

```sh
python -B archive.py
python -B measure.py
python -B orientation.py
python -B repeat.py
python -B precision.py
python -B verify.py --raw
```

The scripts cache a single HTTP range at a time and require HTTP 206 with exact boundaries. Three headers and 50 nonoverlapping blocks total **709,194,240 bytes**. Each block contains 16 integrations of 36 rows, each 24,620 bytes starting after a 46,080-byte header. The first 44 bytes of each row are metadata, followed by 512 × 4 real, imaginary and weight triples in big-endian float32. All 28,800 rows, including the 32-read pilot, matched source, baseline order and cadence. The raw omission check masks the full spectra before aperture averaging. SHA-256 values refer to ranges only. The raw recordings stay in ignored scratch storage.

[Range manifests](pilot_ranges.json) · [A](A_ranges.json) · [B](B_ranges.json) · [C](C_ranges.json) · [D](D_ranges.json) · [E](E_ranges.json) · [F](F_ranges.json). The [initial lock](plan.json), [pilot lock](pilot_lock.json), [implementation lock](implementation.json), [first results](results_lock.json), [orientation plan](orientation_plan.json), [orientation audit](orientation_lock.json), [repeat plan](repeat_plan.json) and [repeat results](repeat_lock.json) are local hash records without external timestamps. `python -B figure.py` redraws the plot with Matplotlib.
