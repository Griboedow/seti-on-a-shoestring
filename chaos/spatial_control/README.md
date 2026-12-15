# Spatial contrast without a chaotic generator

**A deterministic schedule reproduced the simulated phase contrast.** In the model of [Xu et al. (2025)](https://doi.org/10.1038/s41467-025-60725-1), we held the feed, focus mask and two reflection coefficients fixed while changing which free cells switched together. We compared the authors' 10,000 supplied patterns with an orthogonal binary schedule of the same length and three random controls. The payload uses ordinary eight-phase modulation. These calculations use the [software supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-60725-1/MediaObjects/41467_2025_60725_MOESM3_ESM.zip) and exclude the measured receiver data.

The table gives the percentage of symbols in the correct 45° sector after one fixed reference rotation per position. The model omits receiver noise. The independent column gives the median of 64 trials.

| Geometry | Angle | Supplied | Deterministic | Independent |
|---|---:|---:|---:|---:|
| A | 0° | 100.00 | 100.00 | 100.00 |
| A | 20° | 79.98 | 80.47 | 80.28 |
| A | 40° | 31.10 | 30.76 | 30.80 |
| B | 0° | 100.00 | 100.00 | 100.00 |
| B | 20° | 56.19 | 55.71 | 55.98 |
| B | 40° | 23.48 | 23.81 | 23.69 |

We also tested the coherent fraction of received power. Orthogonality makes the time-averaged field and both complex second moments exactly equal to those expected for independent switching. The [derivation](protocol.md) holds at any receiver position in this linear model. Sector decisions are nonlinear and needed a separate numerical check. Across all six positions, the deterministic schedule differed from the supplied sequence by at most 0.75 percentage points in coherent fraction and 0.49 points in sector accuracy.

All 64 trials in **each** ensemble met the [three-point tolerance](checks.csv) simultaneously for both metrics at all positions. The ensembles used independent switches, balanced columns or spatial permutations preserving each column's free-cell counts. Constant focus gave 100% on both metrics everywhere. The stronger prediction of a 30-point gap to **both** off-axis receivers failed. In A the supplied pattern gave gaps of only 15.05 and 20.02 points at 20°. B passed with 31.94 and 43.81 points. See the [full ranges](summary.csv).

## What remains untested

A follows the demo. B applies the same model to the paper's second source and receiver coordinates. The demo threshold independently recovered the [360 and 174 fixed cells](masks.csv) inferred from the reported fractions. The actual hardware masks remain unverified. A physical comparison would need identical propagation paths, calibrated switching transients, matched noise and timing, and randomized schedule order. These results concern two spatial observables. A predictable schedule could be learned by another receiver. Neither secrecy nor measured bit errors follow.

## Reproduce

Run `python verify.py` with NumPy for the offline geometry, mask, moment and summary checks. For a full replay install SciPy, place the [pinned archive](../spatial_phase/retrieve.py) at `../spatial_phase/scratch/demo.zip` and run `python verify.py --replay`. The loader reads only the numeric pattern matrix. The [protocol digest](plan.json) predates scoring. The [result digests](results.json) cover the model, simulation and summaries.
