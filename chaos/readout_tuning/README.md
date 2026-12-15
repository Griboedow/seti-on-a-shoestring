# When does changing the carrier help a graphene resonator?

**At 1 million symbols/s, changing frequency with drive level cut the measured mean bit error ratio by 61%. At half that rate, the same tuning rule made errors 4.79 times as frequent.** The higher-rate improvement came mostly at weaker drive. Our [prediction](protocol.md) of at least a 25% reduction at the two strongest levels failed at both rates.

[Zhang et al.](https://doi.org/10.1038/s41467-025-65550-0) drove a graphene resonator with an electrical 4-QAM signal and measured the motion optically. We selected the frequency that gave the tightest symbol clusters relative to their radius, using measured reciprocal error vector magnitude in Figs. 2–3. One rule chose a single frequency for all four powers at each rate. The other chose separately for each power. We [froze the choices](forecast.json) before scoring against the measured bit errors in Fig. 4.

## Measured errors per million bits

| Symbol rate | Fixed carrier | Tuned by power | Fixed, strongest two | Tuned, strongest two |
|---|---:|---:|---:|---:|
| 0.5 MBd | 8.46 | 40.57 | 7.96 | 49.45 |
| 1 MBd | 16,399 | 6,428 | 1,629 | 1,481 |

These are averages of published ratios, weighted equally across powers and over the selected frequency and its two neighbors at ±100 kHz. This last choice models frequency tolerance. The experiment did not impose random drift.

| Gate drive | 0.5 MBd, fixed 55.9 MHz | Tuned MHz | Tuned errors | 1 MBd, fixed 54.9 MHz | Tuned MHz | Tuned errors |
|---|---:|---:|---:|---:|---:|---:|
| −31 dBm | 7.26 | 55.9 | 7.26 | 40,867 | 56.0 | 9,832 |
| −28 dBm | 10.68 | 56.3 | 56.11 | 21,472 | 55.1 | 12,920 |
| −25 dBm | 8.63 | 54.9 | 91.61 | 2,854 | 54.9 | 2,854 |
| −22 dBm | 7.29 | 55.9 | 7.29 | 404 | 54.8 | 108 |

At 0.5 MBd, tuning hurt twice and tied twice. At 1 MBd it helped three times and tied once. The direction of the four-power result survived using the center alone and the worst of the three offsets. Even choosing the best single frequency **after** reading the errors gave 8,085 errors per million at 1 MBd. The calibrated power-specific rule did better. At 0.5 MBd the best single frequency in hindsight was the original 55.9 MHz. Hindsight tuning at each power gave 6.77 errors per million there, showing room for a better rule.

Choosing the largest measured response amplitude at each power gave 2,486 and 14,425 errors per million, respectively. A strong response can distort the relative phases of the signal components. [All controls](results.json) include transferring the calibration from the other rate. Applying the high-rate calibration at low rate changed the ranking, with 62 versus 869 errors per million, both worse than the low-rate fixed choice.

## What the drive and light mean

The four drives correspond to **0.79–6.31 μW into an equivalent 50 Ω resistance**. The gate reflects almost all the incident wave. [Methods, Eqs. 12–14](https://pmc.ncbi.nlm.nih.gov/articles/PMC12714777/) put this voltage-based power about 6 dB above incident RF power. The device had a 13 V bias and about 3 μW of incident probe light. The probe reads displacement. Neither equivalent gate power nor incident light measures absorbed mechanical work. Clock, tuning and readout costs are unknown.

Each frequency has one reported 15 s error measurement. The authors report receiver noise, a noisier quality trace at 1 MBd and −28 dBm, and distortion from frequency-dependent filtering even in the linear regime. The calibration and score come from the same apparatus with unknown statistical dependence. This comparison cannot attribute a benefit to chaos or isolate a nonlinear advantage at equal drive. It tests a carrier selection rule on a measured link.

## Reproduce

Run `python -B verify.py` offline with the Python standard library. Add `--fetch` with NumPy for an independent parse of the 3.83 MB [data ZIP](https://zenodo.org/records/17150504/files/data_repository.zip?download=1), or `--raw` for the cached copy. The two stages are `tuning.py --fetch` and `evaluate.py`. The latter handles [two missing edge values](coverage.md) that stopped the original finite-data check. They affected none of the chosen frequencies.

The [calibration subset](calibration.json) and [error measurements](measurements.json) are adapted from [Ce Zhang et al., Zenodo 17150504](https://doi.org/10.5281/zenodo.17150504), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected the measured columns, cropped the grids and expressed frequencies in 100 kHz ticks. The comparison and checks are ours.
