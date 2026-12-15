# Do the eight Ma et al. lines continue off target?

**Six of eight predicted paths rank first in their windows when the two intervening comparison scans are combined.** MLc3, MLc6 and MLc7 also pass in each scan separately. MLc4, MLc5 and MLc8 pass separately in one scan each. For MLc1 and MLc2 the primary test is inconclusive. The six positive windows represent four visits because two pairs share time and pointings.

The clearest additional check concerns **MLc6 near HIP 56802**. From the three target scans alone, the fitted line moves from 1435.943445 to 1435.943753 MHz. The interpolated track ranks first out of 4,049 shifts toward HIP 55875 and first out of 4,051 toward HIP 55884. Those directions lie 28.99° and 29.40° from HIP 56802. The comparison signal peaks at roughly 13% of the target level by the median profile contrast. Every power sample in all three MLc6 comparison windows was checked directly against the Green Bank archive.

This pattern strongly weakens an attribution to the target stars. It favors radio-frequency interference. A single telescope's power spectra cannot establish the emitter or distinguish all forms of sidelobe pickup, instrumental contamination and accidental superposition.

![Individual OFF integrations, frequency profiles and ranks](off_paths.png)

## Evidence by window

ON means pointing at the target. OFF means pointing at another star. In the zero-based sequence 0–5, the first and second OFF scans are 1 and 3. The last OFF lies beyond the ON measurements and is excluded from all primary decisions.

| Candidate | Target | First score | Second score | Pooled score | Pooled rank | Individual scans passing | Recovery at 10% |
|---|---|---:|---:|---:|---:|---|---:|
| MLc1 | HIP 13402 | 2.42 | −0.67 | 1.24 | 412 / 3,656 | Neither | 8.0% |
| MLc2 | HIP 118212 | 2.71 | −0.03 | 1.90 | 97 / 3,903 | Neither | 41.7% |
| MLc3 | HIP 62207 | 7.18 | 4.59 | 8.33 | 1 / 4,051 | Both | 100% |
| MLc4 | HIP 54677 | 5.12 | 2.65 | 5.49 | 1 / 4,012 | First | 97.0% |
| MLc5 | HIP 54677 | 2.59 | 4.71 | 5.16 | 1 / 4,012 | Second | 100.0% |
| MLc6 | HIP 56802 | 5.36 | 4.99 | 7.32 | 1 / 3,996 | Both | 99.6% |
| MLc7 | HIP 13402 | 4.39 | 4.43 | 6.24 | 1 / 4,028 | Both | 100% |
| MLc8 | HIP 62207 | 3.24 | 2.32 | 3.93 | 1 / 4,012 | First | 99.9% |

Scores aggregate within-row ranks. They have **no Gaussian significance interpretation**. Recovery is a diagnostic for a persistent line with exactly the predicted width and trajectory at 10% of the fitted median ON peak, rounded to one decimal percent. [Verdicts](verdicts.csv) contain the separate tail fractions, [individual rows](row_scores.csv) the time and predicted frequencies, and [profiles](local_profiles.csv) the scores at nearby shifts.

For MLc3 through MLc8 in order, 28, 25, 24, 26, 25 and 22 of 32 rows give positive normal scores. Median OFF profile contrast divided by median ON contrast is 11.84%, 11.45%, 4.39%, 13.18%, 2.75% and 4.87%. These are relative to the receiver baseline and have no absolute flux calibration. MLc7 ranks first again in the extrapolated last scan. MLc4 and MLc5 move together about 4 MHz apart in the same visit. MLc3 and MLc8 also share a visit.

## What was already known

[Ma et al. (2023), Table 1](https://seti.berkeley.edu/ml_gbt/MLSETI_NatAstron_arxiv3.pdf#page=7) reported the eight windows and a later follow-up without repeat detections. [Margot et al. (2023), section 4.3](https://arxiv.org/pdf/2308.02712#page=7) had already reprocessed the first four scans. Their pipeline automatically rejected MLc3 and MLc7 on OFF evidence. They saw MLc4 and MLc8 in OFF by inspection and argued for a common interferer for MLc4 and the weaker MLc5. They also reported the reversed drift signs. Their algorithm's drift limits excluded MLc1, MLc2 and MLc6. [Pardo et al. (2025), Table 2](https://arxiv.org/pdf/2505.03927#page=10) flagged the combinations of star and band containing MLc4–6 among the 5% with highest background.

Here the specific question is how the exact trajectory inferred from three ON scans ranks in each intervening OFF scan. This reanalysis uses the same observations. It supplies a separate measurement procedure and a file-level audit, with no claim of discovery priority. The [design note](design.md) was written after inspecting ON data, existing scan and sign notes, and some raw-file equality checks, before measuring OFF track power in this analysis. The separate team's fitted tracks and results were withheld through the primary calculation. The published comparisons above were checked afterward. This was an internal sequencing decision, without external preregistration or a new observation.

## How the test works

1. [Fit each ON scan](fit_on.py) across the entire window. Use a cube-root transform, robust row scaling, a smooth background subtraction and a shift-and-add search over both signs of a broad drift interval informed by the paper. Smooth for drift during each integration. Refine the position, speed and Gaussian width continuously with a bounded matched filter. All 24 [ON fits](on_fits.csv) have drift signs opposite Table 1 on an ascending frequency axis. The first and last MLc6 slopes are +0.208 and +0.172 Hz/s. MLc1 has a much weaker third fit.
2. Fit a quadratic through the three ON centers at their true midpoint times. Predict each OFF frequency at the integration midpoint. Use the median fitted Gaussian width with 0.35 channel added in quadrature. Measure raw power divided by the row median with a positive Gaussian and two symmetric reference Gaussians at ±max(9, 8 widths) channels. The weights sum to zero and have unit response to a centered unit Gaussian.
3. [Rank each contrast](test_off.py) among valid integer frequency shifts in its row. Convert the ranks to normal quantiles using (rank − 0.5) / count. Sum the scores with equal weights and divide by the square root of the number of rows. This bounds the leverage of extreme pixels. Compare against both a single translation applied to the whole track and 100,000 trials shifting contiguous four-row blocks independently, with seed 873142. Count zero shift in the first reference set and use a plus-one correction in the second.
4. Require both upper-tail fractions below 0.05 / 24 and positive sums in at least 75% of four-row blocks. The 24 primary tests cover two individual scans and their union for each of eight windows. The larger tail fraction times 24 is 0.0059–0.0061 for the six pooled positives. These are control statistics conditional on the windows. The search that first selected these events is outside the correction. Neighboring translations are correlated, and interference can vary across frequency and time. The ranks cannot be converted into a probability of extraterrestrial origin.

### Robustness and sensitivity

For MLc3–8 the pooled ranks after dropping the first **and** last two integrations from each OFF scan are 1, 1, 2, 1, 1 and 1. Replacing the quadratic by local straight segments yields 1, 1, 1, 2, 2 and 1. Reversing the predicted time order within each scan yields 612, 2157, 3669, 103, 220 and 2572. Width factors 0.65 and 1.65 leave the six in the top seven shifts. See [all variants](robustness.csv).

The wider profile puts MLc1 second in its pooled window. Trimming boundaries also puts its first OFF scan first. These exploratory choices do not change the primary verdict. MLc2's first OFF ranks eighth but fails the block criterion for its tail fraction after correction. The two high-drift windows deserve caution, especially if a weak or changing line is expected.

[Injection trials](sensitivity.csv) add the exact response of a Gaussian with a fixed fraction of the median ON contrast to every allowable shifted path outside ±20 channels. They reuse the measured row distributions and decision thresholds. At 20% of the ON peak the pooled recovery is 51.8% for MLc1 and 99.4% for MLc2. The table above shows the loss at 10%. An intermittent, mismatched or curved signal can be missed more easily. These conditional tests do not estimate completeness of the original survey.

## Archive and processing checks

* [Source index](archive_index.csv) matches all 48 window/scan pairs to 36 distinct high-resolution Green Bank HDF5 files by identifier and time. The [public index](https://seti.berkeley.edu/opendata) times differ by at most about one second from the actual headers. Native HDF5 start time, sampling interval, first frequency and channel spacing match their cutout metadata exactly.
* [Source check](source_check.csv) takes temporal row 7, 12, 2, 14, 4 or 0 for scan 0–5 respectively. For every window, the 4,096 values match the expected row byte for byte. Across all 96 rows of that candidate and nine possible offsets, the runner-up has at most one equal value. [Full MLc6 comparison](mlc6_off.csv) extends this to all 48 OFF rows, including three already checked. Across the two checks, 93 distinct rows with 380,928 float32 samples match. The rest of the archive was not downloaded. SHA-256 values refer to extracted rows. The file index's MD5 fields identify the source versions and were not reverified against entire multi-gigabyte files.
* The native grid descends. After reversal, the lowest stored center is one channel above the quoted low edge and the last equals the quoted high edge to within 0.000001 channel. Channel spacing is 2.794 Hz for MLc2 and 2.836 Hz otherwise. The published nominal frequencies identify windows. They should not be used directly as the line centers.
* [Coordinate check](coordinates.csv) uses the [2017 observation log](../network/scans.csv) and [time matches](../ridges/crosscheck.csv) for directions. All OFF directions are 2.87°–32.44° from the corresponding target. The gaps between data blocks are 57–132 seconds.
* All 768 released spectral rows have unique hashes. [Copy tests](scan_copy.csv) compare every ON row with every OFF row within each candidate, masking the candidate interval with 110 extra channels at each side. The largest absolute correlation in 18,432 comparisons is 0.0659, versus 0.0760 for the largest shifted control. A positive-Gaussian test using an ON track copied at the same row numbers reaches at most 2.33 in the intervening scans. The corresponding time-propagated score averaged over those two scans ranges from 2.82 to 6.22 for the six positives. Simple scan reuse and edge leakage fit the data poorly. Errors upstream of the archived spectra remain possible.

### Southern declination warning

The HDF5 numeric `src_dej` and public index agree, but 21 of the 48 records have southern declinations inconsistent with the pointing log. For example, HIP 54677 has −13.683889° in HDF5 and −14.99390° in the log. This is present before any local sexagesimal conversion. Neither these header declinations nor a position-only cone match should drive source assignment here.

An empirical explanation fits all sampled southern pointings. For a true angle −(D + M/60 + S/3600), packing the sign on degrees alone gives −10000D + 100M + S. Splitting its absolute value into fields for the sampled nonzero seconds gives D−1, 99−M and 100−S. Reading those fields as signed sexagesimal produces the observed offset. With c = 40/60 + 40/3600, the inverse for these cases is |δ| − 2 ceil(|δ| − c) − c, where δ is the HDF5 value in degrees. Applied only to southern records, it reduces the maximum angular residual across all records from 4,716 to 1.43 arcseconds or less. This is an empirical consistency check. It cannot identify the original software step and is unsafe to generalize to other products.

## Reproduction

Run in this directory within the repository, using its Python requirements. The [pinned Ma et al. archive](https://github.com/PetchMa/ML_GBT_SETI/tree/5f9c006a2960683969d9face28119af4d5b410b5/data_archive) is read by [a SHA-256 checked literal reader](../ridges/read_archive.py). It never executes pickle objects. The pointing log derives from [Enriquez et al. (2017)](https://arxiv.org/abs/1709.03491) and the [Breakthrough Listen L-band data release](https://seti.berkeley.edu/lband2017/downloads.html). This directory contains derived measurements and source identifiers. The original observation products remain with their providers.

```sh
python verify.py
python fit_on.py
python test_off.py
python integrity.py
python figure.py
python verify.py
```

The first command checks the committed tables offline. The fits require the pinned archive, which the reader fetches if absent. For a fresh remote audit, run the following before `integrity.py`. The first command refreshes metadata and can be skipped to use the recorded index. With an empty range cache the two audits together use about 300 MB. They require h5py and hdf5plugin, tested with hdf5plugin 7.1.0.

```sh
python archive_index.py
python verify_source.py
python verify_mlc6.py
```

### Reuse the range reader

```python
from remote_h5 import index, cutout

record = min(index(54677), key=lambda r: abs(r["mjd"] - 57517.10172453704))
assert abs(record["mjd"] - 57517.10172453704) * 86400 < 1.01
mhz, power, header = cutout(record, 1372.987594, channels=4096, rows=(7,))
```

[The reader](remote_h5.py) accepts a dictionary returned by `index(hip)` or a row from `archive_index.csv` converted to a dictionary. Check the epoch and frequency coverage for the requested observation. It returns ascending MHz, a row-by-channel power array and the header. Column `channels // 2` is the nearest native channel to the requested center. The default cap is 9 MB of new data per opening. A typical compressed chunk spans one integration and 1,048,576 channels and transfers about 3 MB. Reading all sixteen rows may require raising `limit` explicitly. Only matching HTTP 206 byte ranges are accepted. Cached blocks live under `scratch/ranges` by source URL, archive checksum and byte interval.
