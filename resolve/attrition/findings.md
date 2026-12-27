# LHS 1817 loses its lead when we exclude scans with damaged cores

The 2014–24 catalog brightness still projects positively on the 2010 W2 phase. **Three of 39 comparison stars matched or exceeded it** after rejecting scans with bad pixels within 1.5 pixels of each star. At 2 pixels eight did. Both miss the [planned 95% threshold](https://github.com/Griboedow/seti-on-a-shoestring/blob/f109675/resolve/attrition/plan.md). With no exclusions or a narrower veto, LHS 1817 ranked first.

![W2 catalog projection for LHS 1817 and 39 comparison stars under five pixel exclusions](rank.png)

## What changes with radius?

We used the [shared waveform](../remnant/findings.md) because individual visit fits lost coverage. A positive projection means the fitted source is brighter at the old maximum than half an orbit later. The table follows the same 39 stars through all cuts. Each star uses its own surviving scan IDs.

| Bad pixel veto | Target scans | Target projection | [Controls at least as high](ranks.csv) | Target wins on paired dates |
|---|---:|---:|---:|---:|
| None | 289 | +0.639% | 0/39 | 39/39 |
| Nearest | 262 | +0.674% | 0/39 | 39/39 |
| 1 pixel | 232 | +0.617% | 0/39 | 38/39 |
| 1.5 pixels | 186 | +0.427% | 3/39 | 24/29 |
| 2 pixels | 129 | +0.191% | 8/39 | Insufficient overlap |

For the last column we refitted both stars only on scan IDs surviving for both. At 1.5 pixels, eligible pairs shared 61–118 scans. The median target advantage was 0.432 percentage points. At 2 pixels no pair passed coverage checks. Among the 25 stars within 0.3 mag of W2 = 7.8, three and six reached the target projection at the two wider radii. The target's perpendicular sine terms fell at the 23rd and 10th percentiles.

**The loss itself was large.** At 1.5 and 2 pixels the projection fell by 0.213 and 0.448 percentage points from the uncut value. The largest declines among the 39 controls were 0.189 and 0.184. Using all 46 stars eligible at 1.5 pixels, one fell at least as much and three reached the target projection. We selected this target after seeing an unusually high uncut value. A large decrease can occur through regression toward the mean, a change in phase coverage, variable stellar emission or detector bias. These data cannot distinguish them.

The [within-visit mask test](../dilution/findings.md) compares the decline with random omissions of the same size on LHS 1817 itself.

## Sensitivity

We [injected](power.csv) a cosine scaled to each control's weighted visit mean before masking. At 1.5 and 2 pixels a 0.6% wave passed in 34/39 and 37/39 controls against the remaining stars. A 1% wave passed in all 39 at either radius. Without a wave or with a 1% twice-orbital cosine alone, 2/39 passed at each radius. These tests hold the noise and missing pixels fixed. All fits reuse the same survey. The weaker ranking warrants caution about the late signal and leaves the [2010 signal](../../phase/findings.md) untested here.

## Comparison set

The [plan](https://github.com/Griboedow/seti-on-a-shoestring/blob/f109675/resolve/attrition/plan.md) fixed the comparisons after the [target results](../remnant/findings.md) were known. Of the [original field stars](../../floor/controls.csv), 48 had catalog entries on at least 120 target scan IDs before quality cuts. We retained the original unsaturated W2 selection. A scan can combine multiple [profile fits](frames.csv.gz) of one star. Stars observed in adjacent exposures share a scan ID. The 2,475 masks covered all 9,788 frame measurements, yielding 9,150 star–scan averages. Mean scan times differed from the target by at most 55.1 seconds. We assigned the target's phase to every star in that scan to compare instrumental effects at the same clock reading.

At each predicted center we read a native [5 × 5 mask](tiles.csv.gz). We used fixed AllWISE positions for field stars and [motion and parallax](../../wings/shared.py) for LHS 1817. We excluded the whole scan for that star if any contributing frame had a [veto bit](https://wise2.ipac.caltech.edu/docs/release/neowise/expsup/sec4_2a.html#maskdef) within the specified radius. This comparison uses masks alone. All four target selections matched the previous check including nonfinite intensities. We have no equivalent confirmation for controls. Stellar motion can also change the effective mask center for field stars.

We fitted one constant per visit and two shared harmonics to the [scan measurements](scans.csv.gz) and scaled fluxes and uncertainties by visit means. Both sine and cosine use the [2010 reference phase](../../epoch/fits.csv). The [eligibility checks](fits.csv) require at least 100 scans initially and 60 retained, at least 14 visits with two or more retained scans, at least eight scans in each time and season group, and a full-rank harmonic design with condition at most ten after removing the visit constants.

## Replay

From this directory use the [project environment](../../requirements.txt). The saved catalog rows and small native masks support an offline replay.

~~~sh
python analyze.py
python verify.py
python plot.py
~~~

[Verification](verify.py) reconstructs the vetoes and weighted scans. It fits common stars, paired subsets and injections independently with QR decompositions and explicit visit constants. For full extraction, refresh the [original cones](../../five/remnant/extract.py), then run [fetch.py](fetch.py) and [extract.py](extract.py) before replay. [Archive links and checksums](masks.csv.gz) cover the NASA/IPAC IRSA and AWS copies of each NEOWISE W2 mask.

[Both targets](../README.md) · [All results](../../RESULTS.md)
