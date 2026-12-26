# A strong polarization ripple fails across a frequency gap

**The 44.225 ns prediction failed in the second MeerKAT subarray and on two ASKAP dates.** In the [fixed-path test](plan.md) a passive splitter would produce regularly spaced oscillations of circular polarization V across frequency, without putting the same pattern into total intensity I. We used one main pulse of ASKAP J1839−0756 on 18 February 2024. The UHF oscillation looked strong in both time halves. It later proved sensitive to the comparison intervals. The [moving background](background.md) also has a different Faraday rotation from the pulse, consistent with foreground or instrumental contamination.

| Data | Channels | Fitted V coefficient | V score | Blank score | I score | Block rank p |
|---|---:|---:|---:|---:|---:|---:|
| [MeerKAT UHF](forecast.json), choice | 977 | −4.43% | −16.02 | −5.64 | −3.30 | 0.00049 |
| [MeerKAT S](test.json), transfer | 783 | −0.18% | −0.65 | −2.49 | +2.30 | 0.369 |
| [ASKAP](ASKAP.csv), Feb 6 | 286 | +0.82% | +2.55 | −0.80 | +3.14 | 0.079 |
| ASKAP, Mar 15 | 276 | +0.50% | +1.00 | −0.52 | −5.82 | 0.591 |

Coefficients are fractions of a smoothed intensity template. Scores compare normalized shapes. UHF ranks include all 14,801 delays. We [froze the sign and delay](forecast.json) before examining S-band V. The first and last S halves gave +0.19 and −1.36. Doubling the sign-flip block length gave p = 0.002 in UHF and 0.337 in S. Sign symmetry and independence across blocks can fail for a long ripple. The [ASKAP check](controls.md) used two-sided ranks because instrumental conventions may differ. The coefficient on the [overlapping UHF channels](amplitudes.csv) was −3.16%. Neither date beat its intensity control.

## The comparison intervals contain a moving fringe

Before comparison subtraction, the UHF coefficient was −2.29% on the pulse and +2.83% and +1.45% to either side. Its strong [time dependence](baseline.csv) led to a [background check](motion.md) after the failed prediction. The following figure shows delay spectra of the data, with each panel scaled separately. The color is the magnitude of a frequency projection in units of channel scatter. No interpolation between time samples is used.

![The fitted delay drops from about 44.6 to 42.2 ns through both frequency bands and extends into the first and last quarters of total intensity.](background.png)

On the first and last quarters of V, the best common quadratic delay in ns was 43.694 − 1.236x − 0.311x², where x is time in thousands of seconds relative to the file midpoint. [We fixed this curve](trajectory.json) before checking the time-resolved intensity projection. In **both** subarrays the total intensity phase from the first quarter transferred to the last better at this curve than at all 228 [offset controls](diagnostic.csv). These are descriptive ranks on a selected feature. Integrated I was already used to define the gates and remove simple leakage.

The [quadratic fit](background.csv) outperformed linear motion and a frequency-independent phase rate. Interpolating it through the middle predicts −2.37 percentage points of the −4.43% UHF coefficient, leaving −2.07%. In S it predicts −0.88%, leaving +0.70%. The changing background can account for a substantial part of the UHF projection. Its origin is unresolved. A background source, propagation or receiver interference could contribute. The archives do not provide a unique reflector location. The inferred delay corresponds to a path difference, not a physical object size.

## Sensitivity

Of [128 added ripples per case](sensitivity.csv), 1 passed with the right sign and delay at 3% amplitude, 128 at 10% and 128 at 30%. None passed at 30% with a dispersive phase, a quarter-cycle offset or an upper-band reversal. Adding the UHF coefficient to each ASKAP spectrum passed both tests. These are additions to the measured V spectra at fixed masks and weights. Weak or band-limited components can easily escape the test. The two MeerKAT receivers share a site, source and observation.

## Reproduction

The four compact NPZ files hold channel summaries derived from [Lee et al.](https://arxiv.org/abs/2501.09133), [Zenodo](https://doi.org/10.5281/zenodo.14043008), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Use the repository environment in this directory. The three search steps and independent checks run on these summaries and the saved [motion table](motion.csv). Other steps retrieve checksum-pinned source files using the local cache.

```sh
python inputs.py
python search.py choose
python search.py check
python search.py sensitivity
python controls.py
python motion.py fit
python motion.py check
python verify.py
python figure.py
```

All tables, arrays, forecasts and the figure reproduced byte for byte. An [independent least-squares calculation](verify.py) integrates each rectangular channel explicitly and checks the full delay choice, 20 scores, four amplitudes and eight early-to-late phase transfers. The time axes use file durations and bin order. The printed MeerKAT MJD midpoints conflict with start times and spans. The two pulse gates use their own intensity maxima.
