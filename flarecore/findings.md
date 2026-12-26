# How much of a flare could arrive in one read?

**No peak lost the required 15% of its excess.** In TESS a narrow flash inside a stellar flare could brighten the six fast samples averaged over two minutes more than the simultaneous onboard trimmed sum. We kept both products on one flux scale and required the difference to reach five robust noise scales as well. This revisits a set of already selected peaks. [Frozen measurement](plan.md)

## Two close calls

Of 247 [supported peaks](../quality512/findings.md), five in Proxima sector 38 had different aperture masks. Among the remaining **70 first and 172 later** peaks the two largest positive discrepancies relative to noise were on AP Col in sector 109, both with zero flags on both products.

| Slow cadence | Excess above baseline | Fraction missing | Noise scales |
|---|---:|---:|---:|
| 2234113 | 2.83% | 13.31% | 8.34 |
| 2240432 | 2.07% | 11.63% | 5.29 |

There was no negative counterpart. Keeping only slow groups with zero flags left 161 peaks. Keeping only groups with six unflagged fast exposures left 201. Neither subset can recover a pass. At displaced times there was **one positive in 1,423 controls**. Proxima sector 65 cadence 1340508 reached 5.09 scales. All flags were zero but the fast average was only 0.013% above its local reference. A deficit in the slow sum can generate a large discrepancy without a conspicuous fast pulse. The displaced test uses the original peak's threshold and is not an estimate of a flare false-alarm rate. [Coverage](coverage.csv) · [Peaks](peaks.csv) · [Controls](controls.csv)

## Read boundaries change the result

We shifted 30% of each peak's integrated excess into one two-second read and simulated both products with the same photons. At the measured thresholds **351,806 of 495,616** trials passed. Dividing the same fluence equally across two adjacent reads within a 20 s block gave **zero**. Smooth controls also gave zero. At a 15% share in one read only 1,216 passed. Typical measured scatter was 3.15 times the model estimate. Using just model noise would give 495,579 passes at 30%. [Calibration](recovery.csv) · [Records by peak](trials.csv.gz)

The [new timing test](timing.md) used random pulse centers. Each row has 495,616 simulations, including both AP Col peaks. The second noise treatment adds a measured out-of-peak residual to the noiseless response.

| Width | 30% in pulse | 30%, measured residuals | 50% in pulse |
|---|---:|---:|---:|
| 0.1 s | 69.5% | 82.3% | 98.9% |
| 0.5 s | 63.4% | 76.5% | 95.0% |
| 1 s | 55.8% | 69.1% | 90.1% |
| 2 s | 40.2% | 54.2% | 80.1% |
| 3 s | 23.9% | 37.7% | 65.3% |
| 4 s | 5.2% | 11.4% | 46.3% |

The two-second pulse passed **199,337** times, 56.7% as often as placing the whole pulse in one read, below the predicted 60%. At four seconds and a 30% share **every one** of the 25,935 passes in the photon model crossed a 20 s boundary, so two groups could each clip part of the pulse. At 50% a single clipped read can again remove enough fluence. [Timing counts](timing.csv) · [Per-peak timing trials](timing_trials.csv.gz)

This answers a conditional sensitivity question. A pulse changing the original selection, saturating pixels or altering quality flags could behave differently. All simulated fractions refer to the measured two-minute excess, not the energy of the whole flare. The two observed discrepancies do not give a unique pulse width or origin.

## Reproduce

First reproduce [the paired sample](../quality512/findings.md) with its unmodified archive files. Here run `python excess.py`, `python simulate.py`, `python timing.py` and `python verify.py`. The latter checks that trial groups partition correctly, remeasures the displaced control and tests fluence conservation.
