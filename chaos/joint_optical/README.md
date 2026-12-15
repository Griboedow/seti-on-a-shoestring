# Can the same optical clock, nonlinear rule and code recur?

**No star passed all three checks.** In 2,029 usable follow-up sectors on 585 stars, one star repeated a parity rule. Its strongest estimated periods differed by 27.5%. Six additional observations show how persistent brightness can imitate that code.

## Three predictions for each star

Imagine a transmitter holding each intensity level for one symbol. The distance from the local baseline follows a nonlinear rule. A level above or below the baseline carries a binary choice. A check bit constrains the parity of each group of signs. Ordinary brightness changes can trigger part of this test.

We searched the [TESS two-minute light curves](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html) for a 5–24 minute symbol clock. The [receiver](receiver.py) learns a correction to a linear predictor of magnitude ranks and searches for words of 5–12 bits with even or odd parity. It estimates the timing again on later data, preserving gaps and keeping one word alignment per sector. The duration must agree within 0.5%. The magnitude predictor, width and parity label are frozen. Both corrected and raw aperture measurements must pass, with a check against the sky background. These flux products share exposures.

The [plan](protocol.md) gives the estimator, thresholds and earlier work. We saved [all A scores](training.csv), [one choice per target](forecast.csv), the [fitted models](models.json.gz) and [input hashes](lock.json) before the B analysis. These local checkpoints have no external timestamp. A usable star needs one evaluable A sector and at least one evaluable B sector. Short or gapped sectors, crowding and insufficient complete words remove coverage.

| Sample | Stars selected | Usable A | Usable A and B | Usable B sectors | Repeated clock | Repeated rule | Repeated parity | All three |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [Planet hosts](../../facets/protocol.md) | 255 | 219 | 217 | 1,577 | 0 | 0 | 0 | 0 |
| [Earlier optical targets](../optical/findings.md) | 248 | 160 | 156 | 240 | 0 | 0 | 0 | 0 |
| [New visits](../joint_visits/README.md) | 272 | 219 | 212 | 212 | 0 | 0 | 1 | 0 |
| Total | 775 | 598 | 585 | 2,029 | 0 | 0 | 1 | 0 |

All samples are disjoint by TIC ID. In the first two, the light curves were previously used for other measurements. For the third, we obtained **271 of 272** later products after the A lock. No replacement was made. These are archival visits. All A sectors precede their associated B sectors. Of the 217 evaluable hosts, 216 had two or more usable B sectors for the stronger repeat check.

Among 1,613 usable A sectors, three passed the clock gate, one the nonlinear gate and one the code gate. No A sector passed two. We still evaluated every usable later record for each component. [In B](validation.csv), 23 durations lay within tolerance, but none also met both visits' power requirements. A separate [fixed-duration check](singles_plan.md) of all five isolated A features recovered only the parity flag. The other four [measurements](singles.csv) failed.

## The apparent code at HD 61518

[HD 61518](https://simbad.idia.ac.za/simbad/sim-id?Ident=%403008418&Name=HD++61518&submit=submit) is TIC 267537284. Its signs satisfied a six-bit even rule in the primary search. The strongest estimated duration changed from 23.781 to 17.238 minutes. Both peaks were weak. The forward prediction failed on both visits.

| Sector and choice of duration | Violations in corrected flux | Failure rate |
|---|---:|---:|
| 34, fitted duration | 20 / 138 | 14.5% |
| 89, independently fitted duration | 45 / 300 | 15.0% |
| 89, duration fixed from 34 | 25 / 192 | 13.0% |

At the original duration, consecutive signs agreed 92.6% and 94.2% of the time. A run of six equal bits always has even parity. In sector 89, **403 of 999** random rotations within the retained chunks gave a violation fraction as low or lower while preserving the cyclic correlation within each chunk. This is a conditional comparison on a selected star.

### Six further visits

Before acquiring sectors 35, 36, 61, 62, 87 and 88 we [predicted](persistence_plan.md) that at least three visits would meet the corrected-flux parity cutoff at one or more unrelated durations. We fetched [all six](extra.csv) after [recording the test](extra_lock.json). The original width, label and thresholds stayed fixed.

- **At 23.781 minutes** all six passed the code gate. None passed the clock or prediction gates.
- **At the four control durations** five of six sectors met the corrected-flux cutoff at least once. Four of six passed the complete code gate at least once. Across the 24 correlated tests these counts were eight and six, respectively.
- **Across all word starts** at the original duration, median odd-sum fractions at widths five, six, seven and eight were 50.8%, 15.7%, 50.8% and 19.6%. A simple binary chain with the observed sign persistence predicts 16.9% at width six. It approximates the even–odd difference. The correspondence is weaker at some shorter durations. [All 30 measurements](persistence.csv).

![Six-bit violations across duration choices and counts of ones in the 705 tested words](parity.png)

A [retrospective count](words.csv) makes the effect explicit. At the original duration, 265 words were `000000` and 272 were `111111`. Those **537 of 705** words all pass automatically. Among the remaining 168, only 76 passed and 92 failed. This explains the apparent redundancy without assigning a physical cause to the star's light variations. An independent fair-bit calculation would severely overstate the evidence for encoding.

## Could the receiver recover a genuine test waveform?

The [injection design](challenge.md) fixed noninteger symbol durations, independent visiting phases, a 0.3% longer B period and a hidden parity rule. We added the integrated signal to two real sectors on each of 32 predetermined hosts. Each row keeps all 32 attempts, including coverage losses. Amplitude is the peak relative to median corrected flux. Clock, law and code columns are separate two-visit counts. The last column requires their intersection. On all joint hits the recovered periods, width and parity also agreed with the simulation.

| Waveform | Peak | Clock | Law | Code | Joint |
|---|---:|---:|---:|---:|---:|
| Coded skew tent | 0.1% | 3 | 1 | 2 | 1 |
| Coded skew tent | 0.3% | 12 | 5 | 5 | 5 |
| Coded skew tent | 1% | 25 | 16 | 20 | 15 |
| Coded three-branch zigzag | 1% | 25 | 7 | 20 | 6 |
| Tent without parity | 1% | 25 | 16 | 0 | 0 |
| Independent magnitudes with parity | 1% | 25 | 0 | 19 | 0 |
| Parity label changes between visits | 1% | 25 | 16 | 0 | 0 |
| Periodic waveform | 1% | 25 | 0 | 0 | 0 |
| Original data | — | 0 | 0 | 0 | 0 |

[All 288 trials](injections.csv) use the same pairs. They measure sensitivity on selected backgrounds with no simulation of pixel extraction or pipeline filtering. A successful parity hit specifies a relation among signs. We did not decode a message. The tests share samples, so their probabilities cannot be multiplied. Weak, intermittent, evolving, phase-only and differently coded signals remain largely unconstrained.

## Reproduce

From this directory, `python verify.py` checks the compact tables, source locks, all reported decisions, visit ordering, gap handling and a synthetic transmission offline. Use the [project environment](../../requirements.txt). For a full replay use a separate checkout with enough local storage for several thousand public products. [The sample manifest](../joint_visits/README.md) records the source identities. Cached reductions are used when present. Otherwise the loader verifies archive SHA-256 values before analysis.

```sh
python survey.py A
python ../joint_visits/fetch.py fetch
python survey.py B
python challenge.py
python singles.py
python persistence.py fetch
python persistence.py test
python words.py
python figure.py
python verify.py
```

The replay compares against the archived checkpoints. Machine-specific numerical or compression differences can change a regenerated hash. Preserve the archived files to audit such differences. The [extra-sector program](persistence.py) writes into the same ignored visit cache. The companion calculation in `Griboedow/chaos-attractor-lab`, `docs/frontier-clock-code.md`, treats fair bits, phase search, errors and persistent signs. The [radio experiment](../joint_radio/README.md) tests the three conditions at millisecond durations.
