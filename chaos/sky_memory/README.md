# A return to the same X-ray brightness in GX 339−4

**The earlier observation had the higher hard X-ray rate in every matched
pair. A fixed rule for reading the branch did not reliably transfer.**
For example, 130 days apart in 2010, RXTE/ASM's middle channel measured
7.93 and 7.91 counts/s. Its harder channel fell from 8.73 to 1.54 counts/s.
Swift/BAT independently went from 0.0856 to a background-subtracted rate
near zero. Recent brightness alone was at least as useful for identifying
the branch as a threshold on the simultaneous spectrum.

![Daily matched observations of GX 339−4. Lines link early and late observations at nearly equal ASM B rates.](matched.png)

[Past observations of GX 339−4](https://academic.oup.com/mnras/article/351/3/791/1051582)
already established spectral hysteresis. Our question was whether an observer
could read the branch from a short observation, with calibration transferred
from earlier outbursts. The [six-circuit experiment](../circuit_memory/README.md)
had a controlled return to a nominal coupling. An X-ray count rate depends
on both the varying spectrum and the detector. Equal rates in one band
do not establish equal accretion rates or any ability to steer the source.

## Transferring a reader

We matched earlier and later observations within a factor of 1.10 in ASM
band B (roughly 3–5 keV). No observation was used twice within a pairing.
The hard rate H was ASM band C (roughly 5–12 keV) or Swift/BAT (15–50 keV).
The [ASM bands](https://pos.sissa.it/033/085/pdf#page=3) share detectors.
The [BAT monitor](https://swift.gsfc.nasa.gov/results/transients/Transient_synopsis.html)
uses a separate instrument. Its ratio to B has instrument-specific units.

A threshold on H/B used only the current rates. We fitted it to the
1998, 2002 and 2004 events for ASM, and to 2007 for BAT. Each row has an
equal number of early and late observations. Counts below are correct
branch decisions on individual observations. Ordering two observations
within a pair is an easier task.

| Binning | Test event | Instrument | Pairs | H/B | Linear history | H residual divided by B |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 3 days | 2007 | ASM | 8 | 13/16 | 15/16 | 10/16 |
| 3 days | 2010 | ASM | 2 | 4/4 | 4/4 | 4/4 |
| 3 days | 2010 | BAT | 2 | 2/4 | 4/4 | 2/4 |
| 1 day | 2007 | ASM | 18 | 33/36 | 33/36 | 29/36 |
| 1 day | 2010 | ASM | 8 | 15/16 | 16/16 | 15/16 |
| 1 day | 2010 | BAT | 8 | 10/16 | 14/16 | 8/16 |

* The [primary test](protocol.md) required five pairs per event. Only two
  qualified in 2010. The [daily check](daily_plan.md) was fixed after seeing
  the shortage in B, before fitting or scoring hard rates. Its samples
  overlap the primary data. The two 2010 instruments share the same pairs.
* Both H and H/B were higher on the early side in all [daily pairs](daily_pairs.csv)
  in the two test outbursts. BAT's threshold identified only **two of eight**
  early observations in 2010. All eight late ones were correct. Six of those
  eight late BAT rates were negative after background subtraction. We kept
  those estimates. They do not imply negative physical flux.
* The [linear comparisons](models.json) fitted H to an intercept, current B
  and a trailing mean of B. All four training fits preferred 24 days over
  6 or 12, with a negative coefficient on past brightness. The ratio of
  predicted H to current B thus acts partly as a trend indicator. It has
  extra history unavailable to an instantaneous reader. Successful branch
  classification by this model does not establish an actual 24-day delay
  or explain the full spectrum. ASM residuals still retained information.
* The [full scores](scores.csv) include a constant calibration against absolute
  date, measured B alone, instantaneous regression and a secular trend.
  They reached at most 50% on the full matched test sets. Putting the
  earlier date first would trivially order every pair. The reader receives
  neither time relative to the peak nor labels from the other member.
  Only three of the eight 2010 daily pairs had both expected local slope
  signs. The labels describe the sides of a peak.
* None of the three faint hard-only events yielded a [qualifying pair](daily_coverage.csv).
  We cannot test specificity to complete state transitions. Published
  light curves informed event selection. Matching uses the whole outburst,
  so this is a retrospective readout, with just two test outbursts and
  one later BAT event. No inference about intentional signaling or
  deterministic chaos follows.

## Reproduce

From this directory use the [project environment](../../requirements.txt)
and run `python verify.py`. It replays selection, training, decisions and
all controls from the two bin tables. `python verify.py --raw` also verifies
the reductions from local raw data. `python verify.py --fetch` retrieves
missing raw inputs. `python figure.py` draws the daily comparison.

The [source record](sources.json) identifies the [NASA definitive ASM file](https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/ASMProducts/definitive_1dwell/colors/xa_gx339-4_d1.col)
and [Swift/BAT daily series](https://swift.gsfc.nasa.gov/results/transients/weak/GX339-4.lc.txt).
The 175,440 ASM rows include multiple energy channels per dwell. We used the
same underlying file as the [earlier periodicity search](../accretion/README.md).
The BAT digest covers the time, rate, error, flag and exposure columns of
1,774 daily rows from MJD 53700 to 55709, as little-endian float64 values.
Of these, 1,730 passed quality checks. Later daily updates lie outside the
pinned range. The [training lock](training_lock.json) was recorded locally
before scoring. These digests do not supply independent timestamps.
