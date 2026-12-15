# Can an unpredictable OH field carry a signed echo?

**All four lines were bright enough. The one discovery crossing failed both tests.** At 1667 MHz toward W3(OH), a 10.49 ms delay and 22.37 ms symbol gave an elongation along one axis of the complex lag products. On both unused intervals, an adjacent frequency scored higher than that line. A shared reference worked in favorable simulations, with similar recovery for chaotic and independent random innovations.

![Measured scores, paired sensitivity curves, and the number of longer symbol periods wrongly selected](echo.png)

## What changes sign?

A relay could sample the illuminating wave, delay it and change its sign. The receiver would see the direct field plus a weaker delayed copy. It would have no need to reconstruct an unpredictable trajectory at a distant site. In an ordinary long autocorrelation the positive and negative copies could cancel. We measured the correlation in short windows instead. Two opposite values should fall along one axis of the complex plane. After subtracting the mean, call each complex result z. Our score R is the magnitude of the mean of z² divided by mean squared magnitude. It runs from zero for a circular distribution to one for points exactly on a line.

An axis alone is insufficient. We limited the kurtosis of the projection and required balanced signs, changes of sign, adequate line contrast, weaker sidebands and agreement on the next two stretches. These conditions do not establish two resolved modes. The [protocol](protocol.md) gives the physical hypothesis, prior work, score and controls. The detector is insensitive to the difference between many kinds of reference, including deterministic chaos and ordinary noise.

## Observations

The earlier [OH study](../masers/README.md) established the four line centers and informed this selection. We used 320 **new** byte ranges from seven raw Green Bank recordings in the [W3(OH)](https://seti.berkeley.edu/opendata/api/query-files?target=W3OH) and [S269](https://seti.berkeley.edu/opendata/api/query-files?target=S269) directions. The three on-source partitions last 2.863 s each per field. The near test starts 11.45 s after discovery. The later one starts 658 s after discovery at W3(OH), and 229 s after discovery within the S269 pointing. Two W3(OH) lines share raw samples. The file manifests cover 336,609,280 bytes in total, counting each range once. They record local SHA-256 digests and archive identifiers. The source URLs use HTTP, and we did not verify whole-file hashes.

The search covered 29 delays from 1.40 to 11.18 ms, three durations from 5.59 to 22.37 ms, two linear polarizations and their summed products, and eight alignments. We kept [one choice](forecast.json) per line from 2,088 settings. Only the unknown alignment and phase axis could change on later stretches.

| OH line | Selected delay | [Fit R](fit_scores.csv) | [Near R](near_scores.csv) | [Later R](far_scores.csv) | Empirical tails, near / later |
|---|---:|---:|---:|---:|---:|
| W3(OH) 1665 | 1.40 ms | 0.328 | 0.131 | 0.150 | 1.000 / 1.000 |
| W3(OH) 1667 | 10.49 ms | 0.339 | 0.176 | 0.111 | 0.960 / 1.000 |
| W3(OH) 1720 | 7.34 ms | 0.309 | 0.226 | 0.189 | 0.675 / 0.925 |
| S269 1665 | 10.14 ms | 0.384 | 0.179 | 0.223 | 0.955 / 0.740 |

All selected 22.37 ms. Longer windows produce fewer independent points and can yield larger chance maxima. No subsequent score reached 0.25. For S269 the [offset direction](off_scores.csv) gave 0.207 against 0.223 on source. For each of 199 reference trials we randomized the Fourier phases within each block, preserving both polarization spectra and their cross-spectrum. The empirical tail compares each fixed forecast with the [near](near_null.csv) or [later](far_null.csv) maximum over all four lines, including phase reacquisition. It does not measure a probability of technology.

## How much of an echo was recoverable?

The [receiver experiment](challenge.md) models the source and background separately using the observed two-polarization spectra. We inserted the delayed component after the band selection, before adding simulated receiver noise. The truth label required the correct delay **and** symbol duration, a successful search and both follow-up gates against the original empirical cutoffs. The [1,440 trials](trials.csv) share measured spectra. These are favorable synthetic benchmarks, without a population or transmitter limit.

| Copy amplitude relative to source | [Chaotic reference](sensitivity.csv) | Independent reference with matched marginal |
|---:|---:|---:|
| 5% | 0/96 | 0/96 |
| 10% | 1/96 | 1/96 |
| 20% | 23/96 | 17/96 |
| 40% | 40/96 | 42/96 |
| 80% | 43/96 | 43/96 |

At 40% the chaotic reference gave the right delay in 95/96 trials. Of 61 passing trials, 21 combined several symbols into one. The 40 exact recoveries had 234 errors in 11,376 test symbols after resolving a global sign ambiguity per interval using the truth labels. That optimistic conditional error rate was 2.06%. On the [brightest line](line_sensitivity.csv) it was 1 error in 3,152 symbols. Including a copy of the receiver's own noise would give an artificially favorable benchmark.

A periodic eight-step timer passed at the exact settings in 72/96 trials. A smooth sinusoidal gain passed in 7/96. A static echo passed once at the wrong settings. No-copy controls gave no pass. Even a perfect signed echo would need a further test for information beyond a simple repeated pattern.

## What makes the proposed path difficult?

The [physical estimates](limits.md) show that a passive single-aperture relay seeing the same point-source intensity per solid angle as Earth would need a very large effective area. The fixed-axis detector is also fragile. A differential path change of only 2.25 cm across one 2.86 s partition reduces the ideal moment by 10% at 1665 MHz. A changing path could hide a strong signal. These costs favor testing a shared source with active gain and a detector that follows differential motion.

## Replay

`python verify.py` redoes all sky decisions from the retained complex averages, 398 randomized maxima, the checks on physical scales, the complete sensitivity table aggregation and a seeded set of 15 simulated trials. Add `--all-trials` to repeat all 1,440 simulations. With the original ranges cached, `--raw` checks every digest, packet and projection. The local [plan](plan.json) and [discovery](lock.json) records have no external timestamp. To retrieve and rebuild in this directory with the [project environment](../../requirements.txt), run the following in order.

```sh
python search.py train
python search.py validate
python challenge.py
python limits.py
python figure.py
python verify.py --raw
```
