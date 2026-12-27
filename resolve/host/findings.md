# Did the fainter member of HD 139139 cause all 28 dips?

**A loss on star B alone predicts a redistribution of light that K2 did not show.** In an exploratory test that follows the telescope motion, the measured shape score was +0.098. Dimming B by the amount needed to explain the events predicted +0.892. Dimming the bright star A predicts −0.050, close to the zero expected from a fault confined to the central detector column. We cannot distinguish those last two explanations with this measurement.

![The K2 stamp with column 550 hidden, and the measured shape score compared with shifted schedules with and without a loss on star B](shape.png)

## Why brightness and shape give different information

The stars are about 3.3 arcsec apart, less than one K2 pixel. The brighter star saturates the detector. We discarded **every pixel in column 550**, including the ends where [most of the missing light appeared](../../five/irregular/findings.md). We then divided the remaining pixels by their own sum. A proportional change throughout the remaining image is invisible by construction.

Star B supplies about 5.34% of the combined light using Gaia G as a proxy. To remove the same amount of light, B would have to fade by nearly 18 times the fractional change needed on A. The shared image should then change shape as the blend loses B's contribution. Missing light from A produces the opposite change at a much smaller scale. A [separate analysis](../light/findings.md) tests absolute brightness.

## What we tried in order

1. The [first test](plan.md) learned one set of pixel weights per half of the campaign from quiet exposures in the other half. It recovered **246/510** injected B schedules at the 99th percentile cutoff, below the required 80%. The observed score was +0.531. Keeping raw counts with approximate offset removal gave +0.570. Neither identified the host.
2. Before measuring that score we noticed that adjacent column 551 also approached saturation. [Summing its rows](saturation_plan.md) before fitting improved recovery to 430/510. The observed +0.327 was still inside the simulated B range. [All fixed-weight fits](scores.csv) and [shift results](replays.csv) are retained.
3. After seeing those outcomes, we [specified weights that follow the pointing and time](motion_plan.md). Each eighth of the campaign was held out in turn, with an extra day on either side removed from training. The spatial contrast can now follow the moving image. We kept the precaution of summing column 551. This model choice is exploratory and the same 28 events supply all tests.

| Moving weights | Observed | First half | Second half | Expected on B | B trials, 1st–99th percentiles | B recovered |
|---|---:|---:|---:|---:|---:|---:|
| Sum column 551 | +0.098 | −0.013 | +0.163 | +0.892 | +0.517 to +1.248 | 509/509 |
| Keep all remaining pixels | +0.135 | +0.137 | +0.134 | +0.907 | +0.548 to +1.243 | 509/509 |
| Sum 549 and 551 separately | +0.077 | −0.040 | +0.146 | +0.878 | +0.517 to +1.236 | 508/509 |
| Omit 551 as well | +0.101 | +0.049 | +0.131 | +0.844 | +0.461 to +1.184 | 509/509 |

The [moving tests](motion.csv) all disagree with this particular common B model. Letting each event have its own free depth in turn gave [remaining scores](omissions.csv) from +0.002 to +0.125. None approached the B prediction. The [fixed-weight omissions](events.csv) were less decisive. We cannot rule out individual B events, mixtures or a different sky position.

## What if the star is in the wrong place?

A deliberately broad [response test](moved_response.csv) exposed a weakness. Seven of 44 configurations missed the required sensitivity, all with offsets of +0.30 pixel in column or −0.30 in row. The [initial test](response.csv) had even less power. We therefore [calibrated the location on 43 field stars](../position/findings.md) and used recorded stellar images as alternatives to the response model. All 43 location checks and all six adequately sensitive measured profiles still disfavored the shared B explanation.

## How the score works

Let W be the remaining pixel fractions, r their total before normalization as a fraction of all the light, P the fraction of B in each of these pixels and b their sum. Removing a fraction d of the **total** light from B changes W to (rW − dP)/(r − db). We weighted the small-loss direction (bW − P)/r using the inverse covariance of quiet residuals, regularized by 1% of the pixel variances with a floor. The weights have unit average response in training. In the moving fit we included products with the two pointing coordinates and time. We projected the [exposure-integrated schedule](../../smear/events.csv) and the shape scores off daily time splines and pointing terms in each held-out interval. The result is a signed coefficient in units of the tabulated depth pattern.

We inserted losses of 0.88 times the published depths, matching the [earlier direct recovery](../../five/irregular/findings.md), then renormalized the wings. We retained circular shifts with enough projected signal after excluding the original events and their two-cadence buffers. In the [509 moving replays](moved_replays.csv), 6 unaltered and 3 A injections exceeded the threshold for B. The correlation of the unaltered shape and full-light scores was −0.027. The highest tenth of full-light scores gave mean shape −0.025.

The measured statistic uses relative light outside column 550. The original quality mask, earlier position fit, training normalization and artificial-loss scales make some use of total light. The replays share data, hold weights fixed and do not simulate well overflow or the discovery process. Their ranks are conditional sensitivity checks. They do not measure the probability of a particular host.

## Reproduce

Run `python shape.py`, `python motion.py`, `python verify.py` and `python plot.py` here with the [project dependencies](../../requirements.txt). The [initial analysis](shape.py) retrieves the [K2 stamp](../../smear/inputs.sha256) and [module 13.2 response](../../halo/prf.sha256) from MAST and checks their hashes. [The moving analysis](motion.py) uses the same files. [Independent verification](verify.py) reconstructs the nominal statistics from the cached pixels using separate interpolation, finite differences, projection and explicit injections. The [fixed](cadences.csv) and [moving](moved.csv) series and [pixel weights](pixels.csv) are provided.

[Both targets](../README.md) · [Other K2 pixels](../neighbors/findings.md) · [All results](../../RESULTS.md)
