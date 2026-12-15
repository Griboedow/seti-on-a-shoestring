# Kepler-27 • checking a putative pulse against 72 stars on the same detector

**The nearby stars did not brighten together. A gap in the analysis can produce a large apparent pulse on just one star.** On a different star, [Kepler-261](../relay/planets.csv) (KIC 2302548), hiding the dates of a Kepler-27 transit changed the measured excess from −11 to +474 parts per million (ppm) without changing the recorded flux. On real neighboring stars a smooth decline with no pulse reproduced much of the apparent signal before and after each of two Kepler-27 transits.

This is a diagnostic of a selected anomaly. The [dynamical d → c forecast](../nodes/forecast.md) at Kepler-27 (KIC 5792202) already failed the early test and had only 11 usable late episodes instead of 12. Neither the large late contrast nor its rarity in an exploratory rotation comparison rescues the prediction. **These measurements provide no evidence for a technological signal.**

## What a missing transit does

The search subtracts a centered running median over 49 Kepler exposures, about a day. For a steadily falling light curve, removing a transit interval leaves mostly earlier, brighter observations just before the gap. That makes the residual negative. Just after the gap the median draws mostly on later, fainter observations, making the residual positive. For a straight line the exact residual equals the slope times the difference between the current time and the median retained time.

The [four-time contrast](../relay/protocol.md) adds the direct measurement, subtracts two individual period-shifted comparisons and adds the combined shift. A comparison from the preceding episode falls **before** the same masked transit of planet c that the next direct window follows. A negative comparison and a positive direct value reinforce one another. The analysis hides cadences 42032–42054 and 63498–63520, including times when the spacecraft was acquiring data.

![Measured Kepler-27 flux, off-window trends and changes induced in other stars by adding a smooth decline](transplant.png)

The initial [single-window intervention](transplant_plan.md) did **not** have enough data on both sides of either leading direct window. Only 4 and 6 eligible samples remained in their left strips, below the required 8. [All 20 blocks per flux product](transplant.csv) retain those failures. In a separate [exploratory extension](paired_plan.md) I treated the two sides of each transit as a unit and estimated one continuous slope across them. I kept the original 24-exposure guard around **all** forecast and comparison samples. This left 45 and 11 usable exposures in the outer strips in Q10, and 15 and 48 in Q15.

I added the resulting lines, −115 and −90 ppm per cadence, to actual neighboring stars and reran the median with and without the Kepler-27 transit mask. The table shows the **change** from adding a line. No pulse was inserted. The ranges are the 10th to 90th percentiles over stars. They do not measure the uncertainty in modeling Kepler-27 itself.

| PDCSAP window | Absolute cadences | Kepler-27 residual, ppm | Line added, quality cuts only | Line added, transit masked | Stars |
|---|---|---:|---:|---:|---:|
| Q10 earlier comparison, episode 2 | 42016–42023 | −719 | −202 | −830 [−1024, −588] | 70 |
| Q10 direct, episode 3 | 42060–42067 | +1291 | −12 | +843 [+631, +1113] | 66 |
| Q15 earlier comparison, episode 9 | 63483–63489 | −628 | +125 | −515 [−626, −336] | 72 |
| Q15 direct, episode 10 | 63525–63533 | +803 | +23 | +717 [+452, +857] | 72 |

In [the four indicated terms](paired_contrast.csv), the two observed signed contributions sum to 39.76 units of the original weighted numerator. The median responses to the masked slopes sum to 32.59, about **82% of those four terms**. These terms account for 39.76 of 69.28 in the full late numerator. The slopes were estimated after target selection. The actual light curve bends appreciably, especially in Q15. These numbers illustrate scale and do not determine a unique correction to the full statistic. For this intervention the calculation uses raw ppm divided by the target’s quarterly scatter. None of those four target terms was clipped. The [SAP measurements](paired_arms.csv) show the same signs. See the [actual intervention values](paired_stars.csv) and [input curves](paired_profiles.csv).

## An example with no injected signal

The full [mask comparison](counterfactual.csv) uses the same unaltered comparison-star measurements at the same exposures. The example below was picked **after** comparing results. Of 20 qualifying distant comparisons at episode 3, KIC 2302548 had the largest four-time PDCSAP contrast after applying the target mask. It has complete coverage of all four terms.

![The recorded light of a different star and the change in its running median and residual caused by adding the Kepler-27 transit mask](example.png)

Using that star’s own masks gives +22 ppm in the Q10 direct window. Adding Kepler-27’s non-transit quality cuts gives −11 ppm. Also excluding the Kepler-27 transit gives **+474 ppm**. The four-time contrast goes from 3.17 with the original masks to 18.11 after refitting the scale under the full mask. Kepler-27 had 15.99. The [other stars](mask_effects.csv) need not show the effect together because their individual slopes differ. The [example measurements](example.csv) show the shift at each exposure. A [separate target-only analysis](../nodes/test/mask.md) checks other transits and alternative baselines on Kepler-27 itself.

## Did other stars or spacecraft restarts explain the event?

I [fixed the comparison sample and tests](protocol.md) [before opening the other stars’ light curves](https://github.com/Griboedow/seti-on-a-shoestring/commit/21a5832). All 72 nearby [DR25 targets](cohort.csv) were on the same output as Kepler-27 in both visits, channel 24 in Q10 and 40 in Q15. Their angular separations were 1.14–9.38 arcmin. I joined the light curves by absolute CADENCENO because barycentric time varies across the field. This check uses ordinary long-cadence light curves only.

| Direct window | Target PDCSAP, ppm | Nearby PDCSAP median, ppm | Target SAP, ppm | Nearby SAP median, ppm | Estimated background, target / nearby, ppm |
|---|---:|---:|---:|---:|---:|
| Q10 episode 3 | +1291 | −7 | +1150 | +3 | −47 / −36 |
| Q15 episode 10 | +803 | +1 | +679 | +50 | −83 / −78 |

* At least 63 and 65 comparison stars contributed at each respective direct exposure. The mean fractions above zero were 49.6% and 47.9%. Resampling whole comparison stars 1,000 times gave central 95% ranges of [−2.19, +0.72] and [−1.80, +1.06] for their median-waveform PDCSAP contrasts. This [bootstrap](bootstrap.csv) measures sensitivity to the star list. Shared noise persists in every resample. Neither split by angular order shows a shared positive contrast in both windows. [Nearby row and column checks](spatial.csv) give PDCSAP values within 29 ppm of zero. The [background](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/archive_manual.pdf#page=17) does track other apertures. As a sensitivity test, restoring the full SAP background **before** detrending still leaves +1044 and +584 ppm. The median operator is nonlinear.
* On the [published weights](../nodes/test/k27_coefficients.csv), the two full leading contrasts sum to 34.20 for PDCSAP and 30.58 for SAP. These are weighted sums in units of each quarter’s robust scatter, **not detection significances**. Subtracting the local median with [coupling estimated outside the protected windows](gains.csv) gives **34.62 and 29.62**. The unscaled one-for-one subtraction gives 35.17 and 30.44. The [comparison stars](ranks.csv) with at least 80% weight in each term numbered 56 for both episodes together, only six with exact coverage. None exceeded the target on that pair. The windows had already been selected on the target.
* The Q10 direct signal starts **43 exposures before** a 41-cadence outage. Q15 begins 82 cadences after a long interruption and five slots after resuming from the isolated [wheel desaturation](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/archive_manual.pdf#page=19) at 63519. The [empirical restart correction](restart_totals.csv) from all Q9–16 target data outside the guards changes the two leading sums to 34.20 and 30.83 before any field correction. The local-only trained model has few starts and gives 37.07 and 31.98. Using the local median in Q10 and Q15 and the distant median elsewhere to learn the restart profile leaves 34.63 and 29.70. Deleting any episode with **any** affected term leaves only three episodes. A typical restart profile cannot rule out individual thermal events.
* [All 11 late episodes](target.csv) used 58 direct exposures in Q9–16. The median from the 64 preselected distant relay systems covers every term and its trained subtraction moves the numerator from 69.28 to 69.47 in PDCSAP, and from 61.50 to 58.65 in SAP. **No individual control covers all 11** at the required 80% per term. The best reaches eight. The three nearby relay systems also lack adequate simultaneous coverage. Of 512 possible distant star-quarters, 478 were available in the existing cache. The [coverage table](coverage.csv) records the remaining 34 as missing. There is no full-schedule individual-star rank. The [per-star data](individual.csv) and [ensemble sums](totals.csv) preserve those limitations.
## Measurement details

[The reimplementation](series.py) accepts zero quality flags, finite times and finite aperture fluxes before removing each star’s own [catalog transits](../relay/mask.csv). The matched reduction additionally applies Kepler-27’s finite-data, quality and transit mask. In the intervention labeled quality, the comparison star keeps its own transit mask and receives only Kepler-27’s quality and finite-data cuts. A centered median requires seven valid samples. Quarterly scatter is 1.4826 times the median absolute deviation of the residuals. The main contrast clips standardized residuals to ±5. The ppm values use unclipped residuals divided by median stellar flux, with SAP flux as the denominator for background. SAP is the simple-aperture measurement after background subtraction. PDCSAP also includes pipeline corrections.

For the target, the four signed-sum inputs in PDCSAP are 29.684034, −2.820520, −22.849712 and 13.922749 in the order direct, first, second, both. Subtract the middle two. The [per-episode terms](arms.csv) include both native and matched masks, while [individual exposures](cadences.csv) and [the surrounding samples](profiles.csv) describe the matched reduction. Every contributing cadence and its 24 neighbors on each side were withheld from the field regression. A Huber fit with a fixed transition at 1.5 standardized units gave PDCSAP gains of 0.538 and 0.170 on 3,215 and 3,575 eligible exposures, respectively. It gave background gains of 1.013 and 1.027. The intercept cancels in a complete four-time contrast.

For [restart ages](timing.csv), [interruptions](gaps.csv) require at least 12 consecutive missing times or fluxes. The [profiles](restart_profiles.csv) separate quarter starts from long interruptions, measuring offsets at ages 0–11, 12–23, 24–48 and 49–97 cadences. The first resumed slot has age zero. The long-term profile excludes desaturation recoveries. The short-term profile then uses the remaining deviations at ages 0–2, 3–5 and 6–11 after desaturation. Offsets are relative to the median outside both types of recovery and use at least 10 unguarded measurements from three starts. Unsupported bins are marked as unknown in the [episode diagnostics](restart_episodes.csv). Neither leader had an unknown bin.

## Reproduction

Use Python with NumPy, pandas, requests, Astropy and Matplotlib. From this folder, these two commands check the published tables, test synthetic controls and render both figures without any network requests.

~~~sh
python verify.py
python plot.py
~~~

For an end-to-end rerun, use the public [Kepler DR25 stellar catalog](https://exoplanetarchive.ipac.caltech.edu/docs/API_keplerstellar_columns.html) and [MAST light curves](https://registry.opendata.aws/stpubdata/). The frozen catalog membership is already included. Running the optional [selection script](select_field.py) repeats the metadata query. The [serial downloader](archive.py) verifies the 146 Q10 and Q15 FITS files against the [published hashes](downloads.csv), totaling 72,532,800 bytes. No pixel files are used.

The remaining inputs came from the existing relay cache. The [manifest](relay_files.csv) lists every reused file, including the target, by URL and SHA-256. A fresh checkout needs those 510 records under the sibling relay/scratch directory, in the qNN.npz and qNN.json formats produced by [the relay fetcher](../relay/fetch.py). To rebuild just that subset on another machine, run the following Python from the relay directory. It uses the public archive one file at a time and reuses any existing files. The 510 light curves total 246,375,360 bytes before caching and include both target files independently checked above.

~~~python
import sys
import pandas as pd
import fetch

sys.argv.append("--replay")
for r in pd.read_csv("../common/relay_files.csv").itertuples():
    fetch.folder(r.kic).mkdir(exist_ok=True, parents=True)
    metadata = fetch.fetch(r.kic, r.quarter, r.url, r.bytes)
    assert metadata["sha256"] == r.sha256
~~~

Run the following from the common directory. Intermediate arrays and FITS files are kept in the ignored scratch folder. The final check also verifies target timing, linear cancellation, the 24-slot guard and the SHA-256 digests of the local FITS files.

~~~sh
python archive.py
python panels.py
python ensemble.py
python restart.py
python transplant.py
python paired.py
python counterfactual.py
python spatial.py
python plot.py --rebuild
python verify.py --files
~~~
