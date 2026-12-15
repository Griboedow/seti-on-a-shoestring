# How long is a giant pulse useful as a phase reference?

**The phase relationship transferred, but it needed frequent calibration.** On 744 unseen B1937+21 pulses at least 30 seconds after initial calibration, the first template gave the expected sign 334 times (44.9%). Updating the template on preceding pulses gave 618 (83.1%) on the very same events. The gain held on both observing dates. No repeated two-band sign pattern met the transmission screen.

![Initial and refreshed projections by age of the initial template, with one panel for each date](age.png)

Circles mark observed fractions. Open circles have fewer than the required 64 pulses. Counts belong to the same test pulses under both calibrations. Bins mix different scattering conditions. The graph does not establish a universal lifetime or a sharp cutoff at 30 s.

## What supplies the reference?

The prompt signal of a giant pulse is unpredictable. Its phase also appears in the delayed, scattered wave. Measuring both can remove the unknown excitation phase if the local propagation response is stable enough. We extended the [original assignment experiment](../parallel_reference/README.md) to the next 2,304 consecutive giant pulses on **each** of two Arecibo dates in [Mahajan & van Kerkwijk's public recordings](https://doi.org/10.5281/zenodo.7901384). Their [study](https://arxiv.org/abs/2305.13274) reconstructed the evolving scattering response. Our test compares two calibrations prospectively on the same later pulse.

We compared the first 160 µs with the 448–608 µs tail and with a control window before the prompt. The receiver combines complex projections in two circular hands at 327 and 352 MHz. A positive real part of the prompt-conjugate tail product means that the relative phase is within 90° of the predicted direction. This is a measurement of natural propagation. These signs have no external data labels.

| Date (MJD) | Within 10 s of latest calibration | Blank, same events | Initial template at age ≥30 s | Refreshed, same events |
|---|---:|---:|---:|---:|
| 58245 | 468/560 (83.6%) | 290/560 (51.8%) | 202/416 (48.6%) | 341/416 (82.0%) |
| 58298 | 450/566 (79.5%) | 293/566 (51.8%) | 132/328 (40.2%) | 277/328 (84.5%) |

Both [predictions](protocol.md) passed on each date. Every one of the 12 [group gains](groups.csv) per date was positive. Only one of 4,096 group sign assignments per date equaled or exceeded the observed difference. This calculation assumes sign symmetry and independent group flips. Shared scattering limits that interpretation. The below-half performance in some late bins could also reflect a changing direction of the residual phase.

A second question asks which of two pulses produced which of two tails. With updated filters **459/563** [pairs](pairs.csv) matched correctly, compared with 434/563 using only the normalized phases of those projections and 300/563 with total intensity. Keeping the original filters gave 319/563. These are pairing counts, not recovered message bits.

## What did calibration cost?

In each group of 192 events we reserved 24 of every 32 for training. We excluded both members of overlapping 4 ms snippets, losing 72 of 4,608 events. The remaining 3,405 calibration and 1,131 test pulses supplied 144 usable sections. Only **24.5%** of the sample served as test events. The median time spanned by a calibration set was 15.55 s and 10.81 s on the two dates. A fresh template uses the most recent 21–24 good pulses of the current calibration section. These are selected and aligned giant pulses. There is no independent event discovery or estimate of the minimum necessary overhead.

## Can the receiver learn on already modulated data?

A pilot-dependent receiver averages away a balanced sequence of unknown phase reversals. We also learned one tail direction per band from a sign-invariant covariance and set its axis by doubling the measured phases. That fixes an axis modulo a global sign. A two-band search on unmodified data requires that each side of the axis occur frequently, that the bands agree, and that both have concentrated phases.

Sign agreement reached **54.2% and 55.1%**, below 65%. Neither date passed the [other checks](signs.csv). Holding the number of plus signs fixed in each band and section, the excess over the [conditional expectation](agreement.md) was 0.97 and 2.71 percentage points. The respective upper tails were 0.323 and 0.082. A common sign change itself leaves cross-band agreement invariant. This test can flag coordination but cannot prove intentional switching.

In an [ideal replay](injections.csv) we reversed whole tails in training and testing. An ordinary receiver with unknown training signs read 585/1,131 correctly (51.7%). The sign-invariant receiver read 764/1,131 (67.6%) with **one orientation learned from labeled calibration per section**. Giving the ordinary receiver clean training recovered 923/1,131 (81.6%). Independent random phase rotations left only 543/1,131 positive ordinary projections. These operations preserve intensity and also act on detector noise. They do not establish that a transmitter can selectively reverse a scattering tail. A time-varying linear channel explains the natural reference without requiring deterministic chaos.

## Reproduction

The example, projections and tables are derived from Nikhil Mahajan's [PSR B1937+21 Giant Pulse Baseband Data Release, v1](https://doi.org/10.5281/zenodo.7901384), available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We extracted windows, fitted the filters and added the simulated sign tests.

The [local lock](plan.json) covers the test, [scoring conventions](scoring.md) and receiver code. It was created before measuring the additional recordings. The separate [agreement check](agreement.csv) followed that lock. The compressed input prefixes could be downloaded independently of scoring. The archive reader parses number buffers without executing serialized objects. The [range manifest](ranges.csv) includes the first study's 17 ranges and 144 additional 12.5 MB ranges (1.80 GB new). Full archive checksums are outside this partial read.

Run `python verify.py` offline in the [project environment](../../requirements.txt). It audits [chronology](layout.csv), [calibration sections](sections.csv), [events](events.csv), [age bins](age.csv), [forecast decisions](forecast.csv), sign and pairing summaries and an independent SVD on a [compact section](example.npz). The [projections](projections.npz) preserve all test measurements. For the full replay, run `python cache.py`, `python replay.py`, `python agreement.py`, `python plot.py` and `python verify.py --raw`. The original arrays are cached locally. Use one BLAS thread for deterministic replay.
