# HD 139139 in the light collected during readout

**The ordinary image recovers the published dips. The second measurement is inconclusive.** It would miss most signals of the reported size. We cannot use the lack of a strong match in the readout rows as evidence for a detector glitch.

![Stacked depth in target pixels and smear rows, with injection recovery](readout.png)

## Two ways of counting light

Every time K2 read out its detector, the light kept falling on it. [Pope et al.](https://academic.oup.com/mnrasl/article/455/1/L36/2589594) used that effect to measure bright stars. We asked if the same effect could help with [28 unexplained dips](https://arxiv.org/abs/1906.11268) in a saturated image. The [prediction](https://github.com/Griboedow/seti-on-a-shoestring/blob/9056aeb/smear/protocol.md) specifies the detector columns, cadence, timing, detrending, score and threshold before inspecting the ancillary photometry.

The three selected columns carry 1.992 million of the 2.083 million electrons per second in the median image. The median sky-referenced raw readings were 26,795 and 26,944 digital counts, close to the estimated 27,289 counts per bank from the direct exposure. A 200 ppm dip would remove **about eleven counts across both banks**. Typical residual noise was about **144 counts** per exposure. Each bank receives only about 1.57 seconds of effective exposure during one long cadence.

| Measurement | Accepted exposures | Touching the 28 boxes | Fitted depth scale | Scatter in scale across shifts¹ | Upper rank |
|---|---:|---:|---:|---:|---:|
| Direct, calibrated | 3,783 | 179 | +0.876 | 0.049 | 1/4,308 |
| Direct, raw | 3,785 | 181 | +0.896 | 0.066 | 1/4,308 |
| Both readout banks | 3,775 | 181 | +0.275 | 1.330 | 0.427 |
| Masked rows | 3,770 | 181 | −0.310 | 2.147 | 0.570 |
| Virtual rows | 3,786 | 181 | +0.695 | 1.397 | 0.327 |

¹ Robust scatter of scores divided by the template norm at the actual placement. A unit signal exactly follows the tabulated box depths. Rounding a transit into a box, clipping and aperture choice can change the recovered amplitude. The event times were discovered in the direct image, so its rank measures recovery of a known feature. The raw counts were summed without corrections, apart from excluding negative missing-pixel codes. The direct flux and the two readout products share a detector and some calibration steps.

## How often could this test have worked?

We added the whole dip train at 256 other placements on the real series and counted scores passing the original upper 1% threshold. Placements overlap. This measures sensitivity conditional on the observed noise, not 256 independent observations. It tests the joint score alone. Requiring both banks to have the correct sign can only lower the success rate.

| Depth multiplier | None | 1× | 3× | 10× |
|---|---:|---:|---:|---:|
| Reuse original rejection mask | 4 | 20 | 143 | 256 |
| Refit mask on each injected series | 3 | **19** | 141 | 256 |

Small changes in the rejection mask affect the boundary. The last row uses a new robust fit for each simulated observation and checks the calculation by direct regression. The first row uses a fixed mask to compute the linear response. The apparent contrast is far below the required rank and the two banks disagree in sign. At the observed depths the power is about 7–8%. Looking elsewhere in the ordinary image is more promising.

## Reproduction

Run `python retrieve.py`, `python prepare.py`, `python measure.py`, `python recheck.py` and `python figure.py` here in order. The [two input hashes](inputs.sha256), [Table 1 transcription](events.csv), [measurements](results.csv), [joint shifts](offsets.csv), [fixed-mask scores](inject.csv) and [refitted scores](refit.csv) are included. The two FITS downloads total about 196 MB. Credit goes to the NASA K2 mission, the Mikulski Archive for Space Telescopes, Rappaport and collaborators and the developers of smear photometry.
