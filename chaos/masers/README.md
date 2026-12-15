# A phase test on four OH maser lines in W3(OH)

**The strongest line retained short-lived field coherence. None of the four forecasts passed the trajectory test.** Three lines met the contrast requirement in both visits. On the strongest, at 1665 MHz, ordinary random-phase signals with the same spectrum reproduced the apparent pattern. The test would also accept some message-free expanding processes.

A [follow-up on S269 and W75S](fields/README.md) used the same receiver on eight additional line windows with offset pointings. Only S269 at 1665 MHz had enough contrast. Across the three fields, four of twelve windows qualified and none passed the phase rule. The other eight had insufficient contrast.

![Spectral contrasts, fixed-bandwidth field correlations and the comparison with spectra preserved](summary.png)

## What was observed?

The [Breakthrough Listen archive](https://seti.berkeley.edu/opendata/api/query-files?target=W3OH) contains complex Green Bank Telescope voltages pointed at W3(OH) on 23 December 2017. We used two 1.074 s excerpts starting 658 s apart. This gives **received electric-field phase** relative to the receiver in two linear polarizations. We estimated phase changes only inside individual recording blocks. These data do not establish an absolute emitted phase or a phase connection between scans. No interferometric baseline, direction-matched OFF or light-curve cycle enters the test.

The [published OH spectrum](https://doi.org/10.1086/505420) supplies the four rest frequencies. An approximate [−45 km/s LSR velocity](https://academic.oup.com/mnras/article/350/4/1253/985954) and observatory velocity locate each search window. The [first scan](A_lines.csv) sets the feature offset. The [second](B_lines.csv) applies it with the predicted Doppler change. The 1665 MHz component is near a coarse-channel edge, so its contrast can include the instrumental band response. Nearby controls are 45.78 kHz away on either side. Multiple maser spots, polarization effects and local interference can contribute to one beam.

## Was there a recurring constraint?

If d is the change in field phase over one step, a simple expanding map could make the next change cluster around g × d + θ modulo a turn. A sender might choose a displacement of +45° or −45° on each update. This would give an average cosine of the prediction error near 0.707 without noise. We learn the angle θ on scan A, then test the **same** angle, integer multiplier, polarization and step duration on scan B.

The [protocol](protocol.md) fixes a minimum score of 0.15, an advantage of at least 0.10 over both nearby bands and limits on simple concentration of the phase increments. It also requires a ratio of line power to mean adjacent power of at least 1.5 in both scans, measured over about 1.97 kHz. We tried [160 settings](A_grid.csv) over the four lines in A. No A choice met all phase criteria. We saved all four [forecasts](forecast.json) with a [local lock](lock.json) before requesting the B voltages and tested every one. The lock has no external timestamp.

| OH line (MHz) | Contrast A / B | Step (µs) | g | A score | B score | Outcome |
|---:|---:|---:|---:|---:|---:|---|
| 1612 | 1.43 / 1.44 | 1,398 | −2 | 0.084 | −0.014 | Below contrast cut |
| 1665 | 14.36 / 15.18 | 87 | −2 | 0.087 | 0.075 | Fails |
| 1667 | 3.51 / 3.68 | 1,398 | −2 | 0.054 | 0.020 | Fails |
| 1720 | 1.67 / 1.67 | 699 | +3 | 0.039 | −0.038 | Fails |

[All decision terms](test.csv) include the neighboring controls. The 1665 MHz score also failed the simple phase-concentration check. In B, 161 of 199 [spectrum-preserving surrogate maxima](surrogates.csv) equalled or exceeded its score. The median for this line alone was 0.078. The surrogates rotate Fourier phases jointly within each line, maintaining its within-block spectral and cross-spectral structure. They represent one conditional noise model. They cannot exclude a nonstationary astrophysical or instrumental origin.

There was genuine short-time correlation in these voltages. At fixed averaging width in polarization zero the normalized field correlation magnitude at 1665 MHz was about 0.38 at 87 µs in both scans, about 0.06 at 262 µs and near the control bands by 437 µs. This [retrospective display](display_plan.md) uses [fixed-width averages](fixed_band.csv). The [A](A_coherence.csv) and [B](B_coherence.csv) search grids change bandwidth with step duration. Neither measure gives an intrinsic source coherence time. A narrow spectrum alone produces field correlation.

## What could the search recover?

We added a known restricted sequence to the mixed central band of both scans, refit all settings in A, and tested in B. At a 350 µs step the [trajectory gate](sensitivity.csv) recovered the correct polarization, time scale and multiplier in **1/64** trials at one RMS, **64/64** at twice RMS and **64/64** at four times RMS. RMS denotes the measured complex amplitude scale at that step on each uninjected line and visit. Each total pools the two multipliers ±2 and eight seeds on each of four backgrounds. The trials reuse data and seeds across strengths.

A changed rule, independent phases and a steady tone each passed 0/32 times. A message-free expanding process with small jitter passed **32/32** times. Thus the rule could identify structure without identifying communication. The [320 trials](injections.csv) measure sensitivity after line acquisition, before the final surrogate veto, with aligned symbols and no simulated sky propagation. They give no general upper limit on weaker or differently timed signals.

## Reproduce

Use the [project environment](../../requirements.txt) and run `python verify.py` here for offline checks. The [A](A_ranges.csv) and [B](B_ranges.csv) manifests preserve the public URLs, file IDs, catalogue MD5 values, byte offsets and actual range SHA-256 digests. The archive provides HTTP links. The 75,657,216 bytes in 60 ranges were checked locally, without downloading or verifying the entire 17 GB files. Channel −1 denotes a padded header. The [reader](voltage.py) checks packet position, format, source, observing frequency and dropped packets. [GUPPI layout](https://baseband.readthedocs.io/en/v4.3.0/guppi/) and [BL formats](https://arxiv.org/abs/1906.07391) describe the input.

To regenerate in a working copy, run in order. The search, intake and repeat commands use the archive when the cache is missing. The last command checks raw slice digests and recomputes all observational scores offline.

```sh
python search.py train
python search.py test
python inject.py
python display.py --measure
python fields/intake.py
python fields/repeat.py train
python fields/repeat.py test
python verify.py --raw
```
