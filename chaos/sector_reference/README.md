# Can uniformly scattered angles define their own phase reference?

**Yes in a model, with a large ambiguity.** A receiver can recover the boundaries between symbols from consecutive phases even when their individual angles fill the entire circle uniformly. A 31-entry periodic table with no message passed the same test. Ordinary phase-shift keying gave better reading accuracy at modest noise.

![Three simulated phase distributions and the relation between consecutive fractional angles. A periodic table also shows both branches of the doubling rule.](sectors.png)

The figure uses the same simulated payload on all three tracks. Only the fractional position changes. The test with a constant sector and no message is a separate control.

## A phase reference without known symbols

Divide a full turn into M equal sectors. Let the sender choose any sector kₙ and let a variable uₙ specify the fraction of that sector to use. For an angular offset α the measured phase is

`θₙ = α + 2π(kₙ+uₙ)/M`.

If sectors are equally likely and u is uniform, the one-point angular histogram is flat. With an independent fractional position at each step, the absolute grid orientation is unobservable. If u doubles modulo one, putting zₙ = exp(iMθₙ) gives

`zₙ² conj(zₙ₊₁) = exp(iMα)` and `zₙ⁴ conj(zₙ₊₂) = exp(3iMα)`.

These relations remove the unknown payload. They work with any sequence of sector choices. A pre-existing [oscillator with a phase-doubling return](https://doi.org/10.1103/PhysRevLett.95.144101) could supply the fractional position if a transmitter had authority over a discrete phase step and limited ability to reset the oscillator. The calculations assume an exact symbol clock and do not demonstrate such hardware. The binary law is algebraically equivalent to an [earlier timing model](../burst_timing/protocol.md). The new test concerns angular reference recovery, payload ambiguity, noise and real measured phase disturbances.

## What remains unknowable?

Even a perfect estimate of the grid leaves **M** cyclic label conventions. With unknown linear phase drift, there are **M²** equally possible labelings. Shifting every label by a + bn modulo M can be absorbed into the carrier phase and slope. In the ideal noiseless model, at fixed M and N ≥ 3, the N−2 modular second differences of the labels are recoverable exactly without pilots. Their values determine the entire sequence given two initial labels. Two known adjacent symbols can therefore supply the missing convention. With pilots further apart some choices can remain. See [derivation, finite precision and uncertainty](limits.md).

## Measurements in simulation

We used 400 samples to choose the smallest order between 1 and 16 meeting the two product thresholds and the dispersion check. We froze that axis for three further groups of 200 symbols. The table shows exact order transfers in 48 trials. Accuracy is the median across **all** trials when the true order is supplied and the global label ambiguity is resolved using the simulated truth. Passing the order test was never required for that conditional accuracy.

| Sectors | Phase noise rms | Transfers | Sector symbols correct | Second differences correct | Ordinary centered PSK with its own reader |
|---:|---:|---:|---:|---:|---:|
| 2 | 3° | 48/48 | 98.75% | 97.7% | 100% |
| 4 | 3° | 48/48 | 97.50% | 93.4% | 100% |
| 8 | 3° | 29/48 | 94.92% | 86.6% | 100% |
| 8 | 6° | 0/48 | 88.83% | 72.9% | 100% |

At 3° the median angular error of the initial estimate was 0.00069 sector with two sectors and 0.00126 with four. The [measured variance](uncertainty.csv) of the averaged products was within 4% of the prediction for all nine noisy settings. Adjacent products use one common phase. Their covariance is negative under independent Gaussian errors.

**Detection and attribution separate immediately.** At 3°, 43 of 48 four-sector acquisitions admitted multiple orders. Independent fractional positions, two-step resets and ordinary centered symbols never met the full rule in [these tests](models.csv). At four sectors and 3°, a fixed 31-entry orbit in a single sector, a continuous trajectory with no changing sector and a clocked deterministic 256-entry table all passed 48/48 times. The control with resets every two symbols still read 97.17% of four-sector choices using the one-step estimate. Sustained chaos is unnecessary for that level of synchronization.

## Using actual radio errors

None of the twelve unmodified [laboratory recordings](../spatial_phase/README.md) passed this phase-doubling test. They used an entirely different modulation. We retained the [measured phase residuals](data.csv) to perturb an eight-sector model with a fresh simulated payload. At the two fixed-focus on-axis positions the order transferred 48/48 times in each case. With switching on axis it transferred **0/48 in both**. Conditional symbol accuracy still reached 92.6% at one of these positions and only 60.5% at the other. The [replays](replays.csv) move measured phase errors to a hypothetical waveform. They cannot establish the performance of that waveform on the actual device.

## Reproduction

The [procedure](protocol.md) and [limits](limits.md) specify the scores. The [initial code](plan_initial.json) failed during the first simulation when stacking group statistics. We corrected the axis order before scoring any sequence and retained both hashes. [The verifier](verify.py) reconstructs the original hash, tests the formulas against direct angles and checks all affine ambiguities, the finite table, model summaries and three full simulation settings.

Run `python verify.py` offline or `python verify.py --all` to rerun all simulated settings. For `python verify.py --raw` first generate the measured radio cache as described in the [source audit](../spatial_phase/README.md). Source data are from [Xu et al. (2025)](https://doi.org/10.1038/s41467-025-60725-1). The tracked outputs contain new aggregate statistics only. The [local plan](plan.json) precedes the [result hashes](record_lock.json) without external timestamping.
