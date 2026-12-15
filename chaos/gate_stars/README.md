# Can a shutter use the order of two samples from a variable star?

**Beta Pictoris was the only star to clear 75% in both visits and both flux products, using the Gaussian receiver.** Its lowest accuracy was 77.22% in the main test and 74.16% in disjoint sections. No star met the full confirmation rule. Ordinary stellar pulsations provided a useful carrier for the simulated selector. There was no need to assume a chaotic source.

| Three-visit panel | Selected | Usable | Best local minimum | Best Gaussian minimum |
|---|---:|---:|---:|---:|
| Active stars | 138 | 115 | 59.54% | 59.60% |
| Nearby planet hosts | 182 | 169 | 74.47% | 77.22% |

Each minimum is over two later visits and two flux reductions for one star. Only 23 of the 284 usable stars favored the local receiver in all four comparisons. The largest advantage maintained across all four was 1.04 percentage points on TIC 159019691, where local accuracy fell below 50%. No source reached the required ten-point advantage.

## What happened on Beta Pictoris?

The [planet-host sample](../grammar_visits/selection.csv) places TIC 270577175 at 19.74 pc. We trained on sector 4 and tested sectors 34 and 87. The following accuracies use the same calibration and disjoint test messages in the first and second portions of each later sector.

| Source section | Local PDCSAP | Local SAP | Gaussian PDCSAP | Gaussian SAP |
|---|---:|---:|---:|---:|
| Sector 34, first | 76.90% | 78.30% | 78.93% | 80.55% |
| Sector 87, first | 74.47% | 75.55% | 77.22% | 77.78% |
| Sector 34, second | 72.95% | 76.70% | 74.16% | 78.46% |
| Sector 87, second | 73.03% | 73.68% | 75.52% | 75.52% |

Shuffling measured values while preserving the original gaps reduced the eight primary accuracies to 48.25–51.14%. The best active star, TIC 149175965, gave local minima of 59.54% and 59.44% in the first and second portions. Its Gaussian minima were 59.60% and 59.81%. The tests share a training visit. The second portions probe transfer in time within the same sectors.

**Ordinary oscillations explain much of the opportunity.** After selection, we ran a [separate diagnostic](pulsations.md) using 12 [published pulsation frequencies](https://wrap.warwick.ac.uk/id/eprint/117683/7/WRAP-transiting-exocomet-detected-broadband-Pictoris-system-Kennedy-2019.pdf#page=8). On the fitted oscillations alone the worst primary Gaussian accuracy reached 86.66%. Removing the oscillations left 64.55%, compared with 74.37% and 76.66% after removing equal-size models shifted by −0.37 and +0.37 cycles per day. The residual still contains useful structure. These [diagnostic fits](pulsations.csv) use the original ungated light curves and do not enter the main decision.

No receiver passed all confirmation checks. We therefore did not open a native shutter-order search. The 75% rule is an operational target. The near miss on Beta Pictoris does not establish a physical boundary at that accuracy.

## What we measured

The [fixed design](protocol.md) extends the [laboratory and Kepler test](../sample_gate/protocol.md) to [138 active stars](../return_visits/README.md) and [182 planet hosts](../grammar_visits/README.md). These TESS records had already been used to search for [quiet times to transmit](../state_slots/README.md). The new test sends one simulated bit in every four-minute frame. A shutter passes one of two recorded two-minute samples. A receiver gets one integrated reading and sees neither the shutter position nor the discarded sample.

The original [decoder](../sample_gate/gate.py) learns on 4,096 ticks in the earliest sector A. The next 4,096 ticks select one neighborhood size and one Gaussian regularization by calibration accuracy. Each decision uses five frames, including two after the bit being read. Neither method gets clean reference frames in the simulated message. We applied the same two choices to the first 8,192 ticks of each later sector B and C, independently in simple aperture flux (SAP) and corrected flux (PDCSAP). Both reductions use the same photons, bits and masks.

The target is 75% accuracy in **each** reduction and both later sectors. A separate local advantage requires at least ten percentage points over the Gaussian covariance mixtures in every comparison. The Gaussian receiver also models the sampling pattern. Its output can use ordinary correlations. Even high accuracy alone would not demonstrate chaotic dynamics.

## How much did the masks cost?

Thirty-four stars fell below the 0.8 crowding threshold in at least one sector. Two more had only 90 and 70 usable calibration decisions, below the required 200. Across the 284 remaining stars, 88.76% of B and C frames had both native ticks. The five-frame test kept 2,048,125 complete center decisions, 88.12% of the possible centers, counted once across the two reductions.

If the same number of valid frames were uniformly scattered within each section, the expected surviving fraction would be only 65.42%. For each section we multiplied the five conditional probabilities of drawing a valid frame without replacement and averaged over sections. Real gaps cluster, leaving long intact runs. The mask is shared by the two bit choices. It can still favor particular segments of stellar or instrumental variability.

## Measurement limits

The gate operates on already reduced fluxes, including noise and exposure smearing. Applying a real shutter before detection would change photon counts, background, extraction and potentially the correction pipeline. This comparison assumes known timing, stable clock alignment, access to the light and enough switching speed. The source does not respond to the selector.

The experimental labels are random and independently generated by the simulator. Recovering them measures an opportunity to use the stellar record as a carrier. It supplies no evidence that a star was already sending those bits. The [TESS archive](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html) gives finite exposures. A native two-minute intensity by itself does not identify which unresolved half was passed.

## Audit and replay

The [frozen inputs](plan.json) cover the design, survey implementation, upstream manifests, common quality mask and inherited benchmark lock. The [primary audit](decisions.csv) contains one row per TIC. The [confirmation audit](checks.csv) uses the later and shuffled variants. All settings are retained as integer half-credits. For example, divide `pdc_local1_B` by twice `B_centers` for the B accuracy at the second neighborhood size. The zero-based `choice` fields select the first maximum on calibration only. Local settings are 9, 33 and 129 neighbors and Gaussian settings are 0.001, 0.03 and 0.3. Empty decision fields mean insufficient coverage.

From this directory use the [repository environment](../../requirements.txt) and run `python -B verify.py` offline. This verifies the input locks, sector assignments, coverage arithmetic, calibration choices and integer decisions. It retrains both methods on the two saved measured examples and repeats their mask-preserving shuffles. The packed fluxes retain the original single-precision values exactly, in PDCSAP then SAP order, with training, calibration, B and C concatenated and missing ticks set to NaN.

The two examples are [Beta Pictoris](tic_270577175.npz) and [TIC 149175965](tic_149175965.npz). Run `python -B pulsations.py` to replay the frequency controls from the first example, also offline.

For a full replay follow the archive instructions in [state slots](../state_slots/README.md) to populate the existing ignored TESS caches in `return_visits` and `grammar_visits`. No state-slot fit is needed. Run `python -B survey.py` and then `python -B verify.py --cache`. The survey checks all regenerated rows and both examples against the saved files. It uses three workers, each with single-threaded numerical kernels. The cache option also compares the packed examples with the original reductions.
