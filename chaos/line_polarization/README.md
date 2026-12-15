# A common polarization clock on two maser lines

**The apparent 22.37 ms alignment did not recur.** We also found a half-symbol ambiguity in the receiver. At the strongest simulated phase change it found the correct duration in all 128 random and chaotic trials, but put the boundaries half a symbol away in 82. The original prediction and failures are retained.

A phase shifter could act on one component of an existing polarized wave. The product of one linear receptor voltage and the complex conjugate of the other measures their relative phase, even when the common phase wanders. With two simultaneous OH lines, a shared phase change could produce related changes in polarization despite different and fluctuating brightness. The receiver needs a stable polarization preference in both lines and a common modulator in front of both emitting regions.

## New voltage samples

The [design](protocol.md) used 192 fresh byte ranges (50,208,768 bytes) in the 2016 GBT W3 recording and the HIP9480 comparison field. These avoid both the [line selection](../maser_targets/README.md) and [moving echo](../drifting_echo/README.md) samples. Each 2.82 s stretch covers 1665 and 1667 MHz simultaneously. In A the line powers were 5.81 and 3.17 times their respective controls. The magnitudes of mean polarized power divided by total power were 0.334 and 0.480. They remained similar in B and C. These are instrumental values, without calibration to a sky polarization standard.

We fit a pair of polarization axes on A to maximize the difference between correlations **within** and **across** symbol boundaries. Half-symbol separation is identical in each comparison. The [frozen forecast](model.json) selects 64 integrations per symbol. Exact packet counts advance the phase between stretches.

| Stretch | Origin in samples | Full symbols | Edge contrast | Cross-line correlation | Total-power correlation | Shift controls ≥ edge |
|---|---:|---:|---:|---:|---:|---:|
| A | 40 | 125 | 0.115 | 0.245 | −0.041 | Fitted |
| B | 24 | 125 | −0.071 | −0.096 | −0.040 | 199/199 |
| C | 0 | 126 | 0.047 | 0.034 | 0.081 | 11/199 |

A just missed the 0.25 correlation cut. Both follow-ups missed the 0.08 edge cut as well. A small miss on A therefore gives no reason to relax the thresholds. [Measurements](measurements.csv) · [Circular shifts](shifts.csv).

## Sensitivity to phase changes

We added two opposite phase shifts on the second receptor **after** mixing and integration, preserving instantaneous total power. The [challenge](challenge.md) uses earlier W3 stretches, 16 placements at each of four durations for each row and sign generator. The columns count accepted trials with the right clock out of 64. Trials share the same underlying observations.

| Phase change | Chaotic map | Random signs |
|---|---:|---:|
| ±15° | 2 | 2 |
| ±30° | 24 | 20 |
| ±60° | 21 | 22 |
| ±90° | 23 | 23 |

At ±90° the accepted map trials had 367 errors in 22,664 later symbols (1.62%), using the initial labels to resolve overall sign. Random signs gave 527 in 25,945 (2.03%). Those numbers exclude every failed acquisition. A quarter-symbol slip in both later visits gave zero passes in 64 trials.

**Why did strong changes fail?** Moving the boundaries by half a symbol exchanges most within and across comparisons. Their difference reverses sign up to end effects. Its largest singular value stays almost unchanged. A fitted axis can absorb the sign flip. The wrong solution then gives negative full-symbol correlation. At ±90° each generator returned 23 correct and 41 exactly half-shifted origins. This defect motivates a separate test that resolves the phase on A before validation.

An identical rotation applied by the receiver to lines **and** guards reproduced the same 23 passes in the very same trials as source-only random signs. Rotating weakly polarized noise can leave little trace. An alternating timer passed 32/64, sinusoidal phase drift passed 26/64 and gain changes on one receptor passed 32/64. A match by this receiver would not establish a message or its location. [All controls](sensitivity.csv) · [Trials](trials.csv).

## Replay

Run `python verify.py` offline to recompute the sky scores from the compact complex samples and check the tables and example trials. For full replay run `python survey.py fit check`, `python simulate.py` and `python verify.py --raw --all-trials` with the [repository environment](../../requirements.txt). The full test rechecks packet metadata, ranges, reductions and simulations. The [first simulation launch](failed_import.json) stopped at a module import in the worker processes. We corrected the module search order before running any trials and retained [both hashes](challenge.json). The [sky plan](plan.json) did not change.
