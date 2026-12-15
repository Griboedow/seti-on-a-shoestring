# Two other fields and their offset pointings

The [unchanged W3(OH) receiver](../protocol.md) found one additional line above the two-part contrast cut. **S269 showed short-term field coherence but no repeatable expansion rule.** None of the four W75S lines had sufficient contrast in the chosen windows. Low contrast is a coverage loss.

We selected [two new fields](plan.md) by available raw voltages on the same OH transitions, including control pointings about two degrees north. Each field has one ON scan and a subsequent OFF scan on 3 November 2017. A and B contain distinct 1.074 s excerpts from the same ON scan, separated by 229.065 s. Source and interference conditions may persist. OFF uses the same instrumental frequencies as B, without another search. The field-specific [forecasts](forecast.json) and [input hashes](lock.json) were saved after examining [320 A configurations](A_grid.csv) and before fetching B or OFF voltage payloads.

| Field | Line (MHz) | Contrast A | Contrast B | Contrast OFF | B phase score |
|---|---:|---:|---:|---:|---:|
| W75S | 1612 | 1.03 | 0.99 | 1.02 | −0.002 |
| W75S | 1665 | 1.13 | 1.10 | 0.98 | 0.006 |
| W75S | 1667 | 1.06 | 1.01 | 1.01 | −0.011 |
| W75S | 1720 | 1.00 | 0.95 | 1.02 | 0.013 |
| S269 | 1612 | 1.04 | 1.02 | 1.00 | 0.002 |
| S269 | 1665 | 1.92 | 1.88 | 1.01 | −0.037 |
| S269 | 1667 | 1.04 | 0.99 | 1.01 | 0.028 |
| S269 | 1720 | 1.05 | 1.03 | 1.00 | 0.020 |

Contrast is power relative to the mean of two neighboring bands in the same pointing. On the [S269 1665 MHz feature](B_OFF_lines.csv), the [first observation](A_lines.csv) selected roughly +15.97 km/s LSRK. At 87 µs the [normalized adjacent field correlation](coherence.csv) was 0.134 and 0.096 in the two linear polarizations of B, against 0.0044 and 0.0047 in OFF. These directional differences are consistent with line emission. The comparison is non-simultaneous.

The independently selected [trajectory test](results.csv) used polarization 1, 1.398 ms steps and multiplier +3. Its score went from 0.054 in A to −0.037 in B, below 0.15 in both. All 199 [spectrum-preserving maxima](surrogates.csv) reached the B value. No setting or source was replaced. The [original sensitivity experiment](../sensitivity.csv) used W3(OH) backgrounds only.

The [12 raw files](files.csv) are identified by their catalogue entries. [A](A_ranges.csv), [B](B_ranges.csv) and [OFF](OFF_ranges.csv) list 216 ranges totalling 302,469,120 bytes, plus individual SHA-256 digests. The parent verifier checks the decisions offline. To reproduce the extension from this directory, run the following in a working copy. A full raw verification also needs the original W3(OH) slices.

```sh
python intake.py
python repeat.py train
python repeat.py test
python ../verify.py
python ../verify.py --raw
```
