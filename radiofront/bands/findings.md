# Can frequency averaging hide a changing radio delay?

**No ripple passed in 49 pulsar–receiver combinations covering 47 distinct pulsars.** The most promising Arecibo result was also testable at Green Bank. The two telescopes gave different answers for B1937+21.

A delay that varies sinusoidally across radio frequency can carry a phase choice while contributing very little to the average arrival time. We predicted that a change in that pattern between visits would point in the same direction in two separate bands. The [plan](plan.md) fixed a spacing of 88.775 MHz, one sixteenth of the hydrogen hyperfine frequency. This search does not require the phase to follow a clock over time.

We checked all 68 NANOGrav narrowband residual tables. Of 376,050 timing measurements on the two L-band systems, **132,636** entered the final fits. Each [visit](visits.csv) needed measurements spanning at least 175 MHz in both the 1160–1390 and 1450–1680 MHz bands. This gave 1,981 [disjoint visit pairs](changes.csv), at least seven days apart, in [25 Arecibo and 24 Green Bank records](sample.csv).

| B1937+21 | Positive changes | Mean cosine | Shifted control | One-sided p |
|---|---:|---:|---:|---:|
| Arecibo | 28/42 | +0.221 | +0.127 | 0.0218 |
| Green Bank | 28/55 | −0.017 | +0.057 | 0.5000 |

A positive change here means the vectors of fitted sine and cosine differences agreed to within 90°. The smallest [p](scores.csv) reached 1 after the 49 comparisons. For B1937+21 both telescopes recovered all 16 simulated 0.1 µs trials. These are separate visit lists. A transient effect could appear at one site and still escape the other.

## What could the search see?

Each simulation added a frequency-dependent delay with a new phase per visit but the same phase on both sides. A common positive shift makes every delay nonnegative. It has no effect on a fit that includes an intercept. We passed the model through the same linear fits, including three alternative spacings.

| Added amplitude | Passes out of 784 | Pulsars with any pass out of 47 |
|---|---:|---:|
| 0.1 µs | 51 | 3 |
| 0.5 µs | 116 | 8 |
| 2 µs | 438 | 39 |
| Median timing uncertainty per record | 533 | 45 |
| 2 µs, unrelated phases | 0 | 0 |
| 2 µs, spacing 100 MHz | 0 | 0 |

[Recovery by receiver](recovery.csv) uses 16 placements in each record. We added delays to the **published timing residuals**. These trials cannot measure signal loss during the survey's own timing fits or channel selection. A stable ripple cancels in the differencing. Scintillation, changes in the pulse profile and correlated calibration errors could all produce apparent agreement. The sign model assumes independent pairs with no preferred relative direction.

## Reproduce

With the [project environment](../../requirements.txt), run `python search.py` and `python verify.py` here offline. For source replay, first run `python reduce.py` to fetch the 639 MB archive and rebuild the [fits](fits.npz). Its axes per system are visit, frequency band, pitch in plan order, cosine/sine coefficient and response. The last axis gives the measured coefficient and the responses to unit cosine and sine at 88.775 and 100 MHz.

Derived coefficients and delay simulations use the [NANOGrav 15-year data set v2.1.0](https://doi.org/10.5281/zenodo.16051178), [Agazie et al.](https://doi.org/10.3847/2041-8213/acda9a), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
