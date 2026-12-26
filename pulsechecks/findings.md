# Three checks on pulsar rotations

**None passed the full [prediction](plan.md).** At J0953+0755 the profile showed an even–odd difference. The total within those windows varied too much for the proposed redistribution. The other searches found neither a repeated mirror relation across eight spins nor a shared clock of paired polarization steps.

## J0953+0755

We used 1,024 Parkes rotations to choose the sign and 3,072 later rotations to test it. Each [measurement](profile.csv) compares even and odd rotations within a block of 32. D measures the difference between two 4.096 ms halves of the pulse. S measures their sum after local background subtraction. Units are summed digitizer counts.

| Interleaved channels | Positive D blocks | One-sided p | Median D | Median S | Allowed absolute S | D at +32 ms |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 63/96 | 0.00144 | 246.8 | 280.8 | <49.4 | 3.2 |
| 1 | 61/96 | 0.00517 | 228.4 | 241.8 | <45.7 | 1.5 |

Both channels saw a shape contrast in the predicted direction. They share the same pulses and receiver. **Both failed the sum criterion.** This gate samples part of the radio profile. Its measured sum cannot establish the energy emitted over a whole rotation.

We shifted D with opposite offsets on successive rotations, leaving S unchanged. Both orientations passed at 0.5 training standard deviations of D per pulse. Neither passed at 0.1. Changing only the left half gave the same D responses at 0.5 but failed both sum checks.

### Simultaneous brightness check

The [follow-up](followup.md) used the 89 complete test blocks covered by [Dawson et al.](https://arxiv.org/abs/2201.05763). Their published Parkes and FAST pulse amplitudes come from template fits. Each agreed with the sign of our combined S in 85/89 blocks. Yet all three had just **47/89** positive blocks. Replacing the mean pair difference with the median gave 38/89 for S, 46/89 for Parkes and 48/89 for FAST. The sign of D was positive in 59/89 with means and 55/89 with medians. Thus the apparent brightness alternation was sensitive to the estimator. This check uses [digitized amplitudes](../chaos/paired_pulses/survey.md) of the same events. FAST does not supply an independent shape measurement here. [Block counts](parity.csv)

At exactly half a cycle per spin, D had only 1.013 times the amplitude of the strongest of 32 [neighboring Fourier bins](neighbors.csv). At this frequency the Fourier coefficient is real and cannot distinguish drift directions. S peaked at 0.49017 cycles per spin with right-minus-left phase changing from −39° to about 0°. Scintillation, bright individual pulses and drifting subpulses remain possible influences.

## Mirror words

The four [MeerKAT samples](plan.md) held 1,493,813 rotations of 1,049 distinct pulsars. We tested whether two changes of brightness in the first four spins reappeared in reverse order and opposite direction in the next four. After training, trimming and allowing for the four-spin timing control, 31,933 of 44,085 test units had nonzero contrast.

**No source passed.** The smallest [one-sided p](mirror.csv) was 0.00732 for J1404+1159, with 19 of 25 nonzero units positive. Its raw mirror score was 0.15 against a required 0.20. The p value reached 1 after the 1,049-source correction.

For each of 48 backgrounds we inserted new mirror words at a random fixed offset. The [receiver](search.py) passed and found the exact offset in 6/48 at half a training standard deviation and 47/48 at twice that scale. It found the right offset in 31/48 and 48/48 respectively before the remaining checks. Independent halves and a single endlessly repeated word each passed 0/48 at the stronger setting. The four-spin timing control deliberately suppresses that repeated mirror. [Trials](injections.csv)

## Vela

We asked whether the two interleaved frequency sets changed polarization together more strongly **within** a 32 µs pair than **between** pairs. Out of 84 test rotations, 82 had at least five usable triples of ticks. Across 3,116 overlapping triples we counted one vote per rotation. The orientation from training held in **44/82** (p = 0.291). Mean oriented contrast was −0.00024 in the first group and +0.00149 in the second. The pooled +0.00082 was smaller than +0.01703 in the displaced window.

Rotating the entire measured linear polarization in paired opposite directions by 5° or 20° yielded 24/24 passes each, with fresh shared signs. Independent signs across channel sets passed 0/24 at 20°. A fixed alternation produced 65 positive rotations but lost to the blank. Its 24 identical replays represent one control. The result depends on the background veto and assumes the whole signal can rotate. [Measurements and replays](vela.csv)

## Interpretation and replay

These tests reuse known observations. The sign tests assume independent, equally likely signs apart from ties. Natural correlations can violate that assumption. We divided 0.05 across three searches and further across the mirror sources. Recovery counts describe only the stated waveforms on these backgrounds.

With the [project environment](../requirements.txt), run `python search.py` here to recompute the primary tables offline and `python verify.py` to check the arithmetic, replay all primary tables and check the summaries. Run `python followup.py` to reproduce the additional two tables. It fetches the pinned [article source](https://arxiv.org/src/2201.05763v1) once and keeps it under ignored scratch. Use `python verify.py --with-followup` to check those two tables against the article as well. No raw FAST record is required.

Derived scores and simulated perturbations use [Li et al., Parkes PX500](https://doi.org/10.25919/5da6f31a8ac95), [Keith, Weltevrede, Karastergiou & Johnston, MeerKAT](https://doi.org/10.5281/zenodo.18980772) and [CSIRO 2019, Parkes P1009](https://doi.org/10.25919/5cd2a7f6e410f), all [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [Parkes gates](../chaos/parkes_count/README.md), [MeerKAT census](../pulsekeys/data/README.md) and [Vela profiles](../chaos/pulsar_swing/data.md) document reductions.
