# Can two chaotic receivers share a clock and a decision threshold?

**The clock transferred. The two independent voltage thresholds did not.** A frequency estimated from 280 ms of plotted analog data put all 41 later command transitions within one sixth of a cycle of a predicted edge. Only 27 of 44 pairs of midpoint decisions were correct. Sharing the better-timed panel's threshold raised that to 44. We tried this correction after seeing the errors. It needs an independent test.

[Wagemakers, Buldú and Sanjuán](https://doi.org/10.1209/0295-5075/81/40005) demonstrated simultaneous two-way communication between chaotic electronic circuits. Each end can use its own oscillator as a reference. Their Figure 5 shows two recovered voltages and their respective commands. We [digitized the drawing](calibration.md) and used the top and middle panels. These are local receiver outputs. A distant telescope would generally have neither. All tests below use the same short illustration.

## What was predictable from the voltages alone?

[Timing protocol](timing.md) · [Measurements](timing.json) · [Threshold follow-up](threshold.md) · [Results](levels.json)

We smoothed each voltage over 2 ms and found two voltage levels from the early values alone. Crossing times between levels voted for a frequency and clock phase. We left a 4 ms gap before checking the last 416 ms. A forecast counts when a true transition falls within one sixth of a cycle of the nearest grid edge. Blank cells between transitions incur no penalty. This measures timing, with no inference of how many information bits were sent.

| Source of clock | Rate on plotted axis (Hz) | Later transitions near grid, top | Middle | Correct midpoint pairs with original thresholds |
|---|---:|---:|---:|---:|
| Both analog outputs | 106.13 | 19/19 | 22/22 | 27/44 |
| Blue alone | 106.38 | 19/19 | 22/22 | 31/44 |
| Red alone | 111.76 | 6/19 | 10/22 | 29/44 |
| Early known commands | 106.30 | 19/19 | 22/22 | 31/44 |
| Nominal rate, phase from both outputs | 80.00 | 7/19 | 6/22 | 19/33 |

The authors report 80 bit/s. On the displayed time axis the early black command crossings favor a spacing near 9.41 ms. We cannot reconcile these figures from the drawing. A transition grid can have several harmonics. The clock test succeeded on 64/64 simulated regular pairs and 0/64 irregular pairs. It requires a sufficiently long train of changes, with at least eight later edges on each panel.

The blue reader had 18 transitions matching all 18 true changes in a slightly shorter interior interval. Red produced 64 changes, matching 11 of 22. Discarding times of unstable readings left **342/449** jointly correct. For one of the four states the readers retained only 19% of the time.

The strongest early clock belonged to blue. Its threshold was 58.1 mV. Red's independent fit set a threshold of 28.1 mV, too low for the later low states. Applying the blue threshold to both gave 44/44 at the original 106.13 Hz clock. Shifting the transferred threshold by ±6.7 mV gave 43/44 and 44/44. Training on the early labeled levels gave 44/44 as well. **Comparable gains matter.** We already knew the results of labeled calibration when proposing this change. Even the chosen timing was permissive, with 35 of 64 tested phases giving perfect decisions after transfer. This is a retrospective diagnosis.

## How closely did the two local errors cancel?

[Initial prediction](protocol.md) · [Joint statistics](joint.json)

For matched gains and matched time coordinates the two ideal differences have the form X = A + D and Y = B − D. D is the instantaneous mismatch between the oscillator outputs. Then X + Y = A + B identically, however poor the synchronization. A linear pair with opposite errors does the same. We checked whether the actual readouts support this model after a labeled calibration of each panel.

| Later time support | Grid points | Wrong blue | Wrong red | Wrong count after adding voltages | Wrong count after separate decisions |
|---|---:|---:|---:|---:|---:|
| At least 2 ms from every known transition | 727 | 0 | 4 | 12 | 4 |
| One midpoint per stable interval | 31 | 0 | 0 | 1 | 0 |
| Full interval including transitions | 1,040 | 39 | 71 | 106 | 95 |
| Simulated exactly opposite errors on the stable support | 727 | 64 | 58 | 0 | 98 |

Counts are the number of inputs high, from zero to two. The 727 stable points oversample 31 intervals and include 527 with both commands low. All four joint states individually had ≥93.8% correct pairs. The stable-time mask uses the true commands. It would be unavailable in operation.

The stable errors had correlation **−0.300**. Summing reduced the RMS error to 0.868 of the quadrature reference, missing the predicted 0.70. Real alignment beat 721 of 726 circular shifts on this gapped support. Removing each state's two means gave nearly the same correlation. Near transitions the protection disappears. Over the full time span the correlation was +0.010. The actual electronics, timing, filtering and plotting conventions are incompletely specified. The two ideal readouts cannot be assumed to have exactly opposite errors.

The engineering opportunity is a locally available reference at each end, plus agreement on the gain and the clock. The experiment gives no measured preference for a chaotic carrier over a conventional shared pilot.

## Reproduce

Run `python -B verify.py` offline to check the arithmetic, decision tables, fitted timing summaries, 128 simulated controls and file hashes. For a full rerun use `python -B traces.py --fetch` and `python -B verify.py --raw`. The [calibration notes](calibration.md) list dependencies, source credit and the seven paths. The original paper and digitized traces stay in ignored local storage.
