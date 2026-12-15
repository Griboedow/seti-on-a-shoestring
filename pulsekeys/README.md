# Two searches for information hidden in radio noise

**Neither of the two original searches passed its preselected thresholds.** The two rules let a receiver look for a relationship even when individual symbols appear random. We chose polarization because the comparison survives a common change of coordinates, and a pulsar key because both machines could in principle observe the same sequence of pulses. Neither requires guessing a message alphabet.

| Prediction | New sample | Strongest individual p after correction | Combined p | Combined threshold |
|---|---|---:|---:|---:|
| [Two polarization triples agree at a fixed 128 μs slot width](voltages/README.md) | 26 Green Bank stars | 0.951 | 0.891 | 0.00625 |
| [Two triples agree at a fixed phase of a pulsar rotation](handedness/README.md) | 191 MeerKAT pulsars | 0.195 | 0.732 | 0.00625 |
| [Four pulse energies predict a choice of two quiet intervals](response/README.md) | The same 191 pulsars | 0.394 | 0.0742 | 0.0125 |

![Individual validation ranks and decision thresholds for the three tests](ranks.png)

## Can a symbol schedule the next one?

The [variable-interval search](intervals/README.md) tested 124 new pulsars and revisited 925 separately. The one new source that passed showed a [second pulse train](intervals/instrument/README.md) matching a nearby pulsar. In simulations its ordinary, regular pulses often mimicked the proposed code. The campaign now covers 1,050 distinct pulsars and 26 Green Bank stars across all tests, excluding pilots.

## Can the sender supply the reference?

The [transmitted-reference search](reference/README.md) used 657 further MeerKAT pulsars. It found no qualifying source. On synthetic transmissions the [paired decoder](reference/search/README.md) kept its accuracy as the receiver's local key degraded. Through that round the campaign covered 926 distinct pulsars and 26 Green Bank stars across different tests, excluding pilots.

## Longer records

A [separate follow-up](deep/README.md) tested 78 additional pulsars, including 77 with suitable response windows. The original population result did not repeat. Longer records raised recovery in [paired synthetic trials](deep/response/README.md). Across the two searches and Green Bank, 295 distinct targets entered at least one test, excluding pilots.

## Coverage

The original searches covered **217 distinct targets**. The [pilot observations](pilots/README.md) are separate. We fixed the [Green Bank rule](voltages/protocol.md), [rotation-based polarization rule](handedness/protocol.md), [four-pulse rule](response/protocol.md) and [pulsar list](data/sample.csv) before scoring the expanded samples. The two polarization experiments use different timing references and independent telescopes. The two MeerKAT rows share recordings.

* [Breakthrough Listen](https://seti.berkeley.edu/opendata/) supplied 104 Green Bank scans, with two target visits and two comparison visits per star. We sampled 416 segments totaling 36.678 seconds on target and the same exposure off target. The pilot covered one ATA field.
* From [12 MeerKAT archives](data/README.md) we drew 192 of 854 eligible pulsars. All 204,849 rotations passed the shared recording checks. Both analyses excluded J1112−6103 because their quiet windows did not fit. After trimming to complete blocks we retained **198,144 rotations**, 47.6 times the [two-pulsar pilot](pilots/response/README.md). Their combined span was 36.15 hours. Only selected parts of each rotation entered the tests, with additional margins for timing and separate training and validation intervals.

## What could have escaped detection?

The most sensitive check depends on the type of signal. In [one Green Bank background](voltages/sensitivity.csv), 24 of 24 synthetic transmissions passed at 25% added power and only one passed at 10%. For a [half-noise-scale response](response/README.md), simulations recovered 7.45% of populations with 10 affected pulsars and 77.15% with 38. Rare, weak, intermittent or differently timed signals remain plausible blind spots. The controls and injections describe the receiver under specific assumptions. These tests cannot determine an extraterrestrial origin or estimate how common transmitters are.

## Reproduce the results

Use the [repository environment](../requirements.txt). From the repository root, run `python pulsekeys/verify.py` for the offline audit or `python pulsekeys/figure.py` to redraw the figure. The audit checks the sample, reruns the primary scores from reduced data and checks the recovery tables. The [pulse archive](data/README.md) and [voltage archive](voltages/README.md) instructions cover raw replay. The repository includes byte ranges and SHA-256 digests for 2,936,010,889 source bytes. The local raw caches are ignored by Git.
