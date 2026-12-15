# Can smooth path changes imitate a sequence of signs?

**Yes.** A constant-amplitude copy with continuous phase excursions passed all three detector gates in **24 of 96** matched simulations. The extra phase never reached ±π/2. There were no discrete reversals, clock edges or payload. A smooth random real multiplier passed 56 of 96. A preferred direction and a repeatable averaging duration can therefore reflect a shared fluctuation timescale.

This is an **exploratory stress test** designed after seeing the moving-path results. We reused the [held-out simulation scenes](challenge_motion.py) shaped by the 2017 spectra. The [seven comparisons](stress.csv) neither add sky data nor change any forecast. They are paired examples of detector behavior, with no estimate of the prevalence of such paths in nature.

| Multiplier or reference | Nominal lag and rate tracked | Width agreed across stretches | Detector gate |
|---|---:|---:|---:|
| `steady`, constant copy | 95 | 95 | 0 |
| `positive`, strictly positive varying gain | 95 | 95 | 0 |
| `gaussian`, smooth signed real gain | 93 | 65 | 56 |
| `angle`, smooth phase only | 55 | 46 | 24 |
| `clipped`, saturated smooth real gain | 95 | 69 | 64 |
| `long_shift`, mismatched source blocks | 0 | 53 | 0 |
| `iid`, original binary control | 95 | 95 | 83 |

Every denominator is 96. The gate requires every [local detector cut](survey.py) and agreement of the freely fitted width with the first stretch on both subsequent stretches, reacquiring the permitted frequency bins, phase and alignment. The tracking column separately compares the fitted lag and all three linear rates with the nominal input, allowing less than 0.1 Hz error. A passing gate need not recover that rate. There is no true symbol duration for smooth changes. No flank, comparison-pointing or surrogate requirement was applied. A null result on the actual sky is unchanged.

## Construction

Each case uses the same direct field, independent receiver noise, nominal lag, linear phase drift and initial phase as the original stochastic-source trial. For each stage the observation is `s + n + 0.4 exp(iθ) b s_delayed`. The 0.4 is a multiplier on field amplitude before the variable gain. The source has independent innovations passed through the measured spectral model. Only its delayed component receives the new multiplier b. The first d samples of the delayed copy are zeroed as in [observe](simulate.py).

The first five cases never read the simulated symbol stream. For each line j, trial i and stage a, initialize `numpy.random.default_rng([905113, i, j, a])`. Indices i run 24 through 47. Indices j run 0 through 3 in order W1665, W1667, W1720, S1665. Stage a is 0 for fit, 1 for near or 2 for far. Smooth a fresh unit normal sequence with `scipy.ndimage.gaussian_filter1d`, reflective edges and Gaussian kernel standard deviation 0.45 times the scene's nominal width (16, 32 or 64 samples). This sets a common smoothing time of about 2.5, 5.0 or 10.1 ms within a trial. It imposes no periodic boundaries. Divide by the population standard deviation without subtracting the finite-record mean to get g. Put `h = tanh(2g)` and `q = rms(h)`.

- The four variable multipliers in the table are `(1 + 0.85 h)/sqrt(1 + 0.85² q²)`, `g`, `exp(1.50 i h)` and `h/q`. The positive gain uses nominal symmetric-power normalization. The real part of the phase-only multiplier is always positive relative to the nominal drifting phasor. The real signed cases can cross zero continuously.
- The last two controls retain the original independent binary signs. In `long_shift`, rotate the delayed source array by 4,096 samples, swapping its two halves after zeroing the leading d samples. At the searched lag the two fields now come from different simulated blocks. A relation still exists far outside the search bank. This is a mismatched-reference control. It does not represent every form of spatial incoherence.

## Reproduction

Run `python stress.py` to check all saved gate decisions, match the two original baselines by line and trial, and recompute two complete seven-case examples offline. The same check is callable as `stress.check()`. Run `python stress.py --all-trials` to recompute all 672 cases. The script creates the table if absent and checks an existing table without replacing it.
