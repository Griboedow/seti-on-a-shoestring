# HD 139139 loses most of the dip signal when a detector column is hidden

**The observed dips look different from a proportional dimming of the whole image.** On 3,729 common exposures the full image recovered 88% of the published box depths. A model blinded to every pixel in the brightest detector column recovered only 9%. A fault confined to this column can produce that pattern. Real planet transits also sometimes lose much of their signal in the reconstruction. The origin remains open.

![Reconstruction of artificial and real occultations after withholding the brightest column](recovery.png)

## How to measure light without the core

[The 28 dips](https://arxiv.org/abs/1906.11268) occur at irregular times and mostly have similar depths. If a body occults the star, photons should disappear across its image. If a detector column loses charge, the rest of the image may still see the full star. The brightest column carries about 62% of the flux. Pointing changes constantly move light in and out of it. A [recent independent investigation](https://mysteriesdept.com/mysteries/hd-139139-random-transiter/sessions/SES0DD2HD6KQY7P/session-1-the-2025-tess-data-searched-and-the-k2-dips-put) describes the difficulty of distinguishing these cases by fitting the pixel response. Another test using [light collected during readout](../smear/findings.md) had poor sensitivity.

We asked a prediction question. Given the shape of the remaining light, what fraction of the full image should lie outside the saturated column? On quiet training images we know that fraction. On each withheld tenth of the campaign, we divide the observed light outside the column by its predicted fraction. The predictor uses the remaining pixels normalized to their own sum, the telescope pointing and time. It cannot see the withheld column or the total image brightness. No known dip or its two-cadence buffer entered training or model selection.

We [fixed the test](https://github.com/Griboedow/seti-on-a-shoestring/blob/aad50cb/halo/protocol.md), then [published the chosen model](https://github.com/Griboedow/seti-on-a-shoestring/blob/a143877/halo/calibration.csv) before measuring its dip response. The robust error on 3,519 out-of-event examples was 247 ppm versus 1,613 ppm for pointing and time alone. There is a long tail. The worst error reached 3.49%. We rejected extreme residuals using the same six-scale cut as the readout test.

## What passed and what failed

The primary reconstruction alone retained 3,736 exposures. It returned a depth scale of **0.128**, with a robust scatter of 0.277 from shifted timings. Its upper rank was **0.325**, far above the required 0.01. Both time halves had the right sign, +0.117 and +0.178. Among the other model families the one excluding external pointing and time recovered 0.351 with rank 0.012. It also reproduced slower stellar variation more closely. It was not the selected model.

| Common exposures, including 176 overlapping the boxes | Measured depth scale | Robust scatter | Upper rank |
|---|---:|---:|---:|
| Direct image | 0.881 | 0.049 | 1/4,308 |
| Reconstruction | 0.090 | 0.283 | 0.387 |
| Direct minus reconstruction | 0.791 | 0.277 | 22/4,308 |

The discrepancy is a useful diagnostic. The timing was selected using the direct image and the comparison curves share detector noise. The reported rank does not give the probability that a glitch caused the events. Half-day medians outside events give a slope of 0.94 and correlation 0.55 between inferred and direct flux. The model without pointing and time gave slope 1.06 and correlation 0.93. Transferring slow variability does not guarantee transfer of a short occultation.

## Try to fool the reconstruction

1. **Alter calibrated pixels.** Inject the same total loss either by dimming the entire stamp proportionally or by subtracting it only from the omitted column. Both cases produce identical direct losses. With rejection masks refitted, 256 shifted tests passed the upper 1% score threshold 256 times in the direct image, **218** times in the reconstructed whole-image scenario and **twice** when only the omitted column changed. The middle 95% of the fitted reconstructed scales ran from 0.47 to 1.51 for a shared dimming and −0.50 to 0.57 for a column change. Positions overlap. We verified the proportional response numerically and the column invariance exactly. The models were frozen at their original out-of-block fits. These injections begin after physical charge collection and calibration.
2. **Dim only one star.** This extra check uses the [Kepler pixel response for module 13, output 2](https://archive.stsci.edu/missions/kepler/fpc/prf/kplr13.2_2011265_prf.fits) to estimate the faint companion's light and assigns the remainder of the observed stamp to the brighter star. We used the Gaia separation from Table 3 of the discovery paper, a nominal companion light fraction of 5.34% from Gaia G, 3.5% and 8% alternatives, position perturbations of 0.15 pixel, three local detector templates and their spatial interpolation. The gain for the bright star was 1.01–1.03 and for the faint star 0.68–0.86. The spatial model misses 10–13% of normalized light summed in absolute residuals and can assign tiny negative fluxes to the primary. This is a stress test of a particular decomposition, without a charge-bleeding simulation.
3. **Try actual planets.** We [fixed twelve observations of confirmed transits](https://github.com/Griboedow/seti-on-a-shoestring/blob/23f56f5/halo_control/protocol.md) and tested them on 11 other K2 stamps. [Four met the coverage and precision criteria](../halo_control/findings.md). Their recovered fractions were 47%, 68%, 100% and 118% of the direct signal. Missing most of a signal is possible even for a real planet. The control closest in removed flux fraction, K2-291, recovered 111% with considerable uncertainty.

The data motivate testing a column-specific origin. They do not establish it, identify the dimming component or support a technological explanation. A different instrument detecting the same type of event with sufficient precision would be far stronger.

## Reproduction

Run the [readout workflow](../smear/findings.md#reproduction), then `python train.py`, `python test.py`, `python simulate.py` and `python blend.py` here. Run the [controls](../halo_control/findings.md), then `python figure.py`. The [model selection](calibration.csv), [separate fits](scores.csv), [matched fits](common.csv), [paired placements](paired.csv), [slower variability](variability.csv), [refitted injections](counterfactual.csv), [linear sensitivity](insertions.csv) and [blend responses](blend.csv) are included. In the half-campaign diagnostics, shifts with zero norm outside coverage are excluded. Data credit goes to the NASA K2 mission and MAST.
