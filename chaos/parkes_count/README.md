# Can the Parkes powers independently recover the pulse count?

**Yes for relative indexing. The original background check failed.** A separate reduction of 2.23 GB of recorded powers recovered the sequence in the paper with a single initial offset. A displaced control window also responded to the pulse. Removing each local baseline separately reduced the control correlation to below 0.02 in magnitude against FAST, with the on-pulse correlation still above 0.92. A separate test of deliberate shifts within a rotation lacked sensitivity to the proposed code.

![Initial Parkes profile and relative count calibration, offset tests against FAST and recovery of simulated shifts](rotation.png)

## Checking the figure against the telescope

We used [Li et al., Parkes PX500](https://doi.org/10.25919/5da6f31a8ac95), the original data behind the Parkes side of [Dawson et al.](https://arxiv.org/abs/2201.05763). The [earlier paired study](../paired_pulses/README.md) extracted both lists from the figures. Here only the FAST track still relies entirely on the plots. This checks a reduction of the same event. Absolute start times in the paper and the recording metadata disagree by up to 19 s. The two files' sample grids join to within 0.34 µs. [File metadata and limitations](survey.md)

The [fixed procedure](protocol.md) recovered 4,232 complete rotation windows. The first 800 nominal rotations gave a local period of **253,051.75 µs**. This is a grid estimate at the telescope, without barycentric corrections. Compared with the published Parkes sequence over its first 800 entries, the best start was raw gate 1 (zero based). Its rank correlation was 0.9992 versus 0.2510 for the next best. No further count or phase correction was fitted.

| Fixed comparison | B, next 1,300 | C, last 1,300 |
|---|---:|---:|
| Raw Parkes versus plotted Parkes | 0.9978 | 0.9975 |
| Raw Parkes versus plotted FAST | 0.9971 | 0.9967 |
| Control 32 ms later versus FAST | −0.3317 | −0.3700 |
| Agreement on local median bits versus FAST | 1,288/1,300 | 1,271/1,300 |
| Same brightest position in eight versus FAST | 151/162 | 149/162 |

Both frequency groups individually exceeded 0.996 in rank correlation against each published track. Every [later count scan](lags.csv) peaked at zero extra offset, including all 344 published entries after the file seam. The brightest-position match exceeded the 90% target. The two negative control correlations missed the absolute 0.15 limit. [Original measurements](agreement.csv) · [Reference counts](reference.csv)

## How a quiet gate can inherit the pulse

A recorder row lasts 131.072 ms. Subtracting its mean carries information about any bright pulse in the row into every other window sharing that row. Inserting a unit template into otherwise empty rows produced coupling between −0.060 and +0.060 depending on position, with a median of −0.025. Against the actual FAST amplitude, subtracting row means accounted for about 46% and 58% of the negative **regression slope** in B and C. Omitting that operation alone left a negative association. Rank correlations themselves do not add.

The [post hoc audit](baseline.md) instead removed a separate constant from the template weights within each gate and row intersection. The resulting [FAST comparisons](baseline.json) gave 0.9205 and 0.9414 on the pulse and −0.0136 and +0.0178 in the displaced gate. This filter suppresses broad structure as well as receiver offsets. It cannot determine the physical origin of every baseline change. The original control remains failed.

## Is spin phase an alternative to storing pulses?

The two-bit files contain total detected power. We measured the longitude of the main pulse within the rotation, separately in two interleaved frequency sums. Their [median absolute differences](longitude.csv) were 160 and 128 µs in B and C versus 3.01 and 3.14 ms in the control. Roughly 9% of fitted peaks in each stream lay at a search edge. Individual pulses can change shape and drift relative to the template. These data preserve no electric-field phase or polarization angle.

The [phase test](longitude.md) used the first 3,900 full raw gates regardless of the plot alignment. Neither the [tent-map nor digital ordering](../permutation/README.md) repeated. We also translated measured pulse windows by up to 3.584 ms in either direction at a fixed clock. This could in principle avoid buffering whole rotations. Both signs require a common positive latency if implemented as physical delays.

| Simulated timing step | Correct map bits | Full map words | Full digital words |
|---|---:|---:|---:|
| 256 µs | 55.5% | 1.7% | 1.8% |
| 512 µs | 61.2% | 3.4% | 3.2% |
| 1,024 µs | 70.3% | 9.3% | 8.8% |

Each seven-bit word used eight pulses. We scored the two frequency sums with known boundaries in 16 repeated placements. These [payload trials](phase_rates.csv) reuse pulses. At the largest step, the unknown-origin receiver picked the right block phase in 12/16 map and 16/16 digital trials. **No injection passed the complete rule test.** A null on the unmodified data cannot exclude such shifts. [Measured order](phase_rule.csv) · [Sensitivity](phase_recovery.csv)

## Reproduction and credits

Run `python verify.py` offline to recompute the pulse template, phase fits and all synthetic phase tests from the [stored gates](gates.npz), and check the recorded correlations and background decomposition. For full reproduction run `python archive.py --fetch`, `python ../paired_pulses/extract.py --fetch` and `python verify.py --raw`. Add `--gpu` to the last command with PyOpenCL installed to cross-check every dispersed sum against the CPU. On the GTX 1080 all 33,472,512 integer sums agreed. There are 16,738,304 raw spectra. We reserved one 2,048-sample row for frequency alignment, leaving 16,736,256 in each of two streams. Run `python figure.py` for the plot.

[Initial decisions](plan.json) · [Phase decisions](longitude_lock.json) · [First measurements](analysis_lock.json) · [Later control](baseline_lock.json). These are local content hashes.

Derived from Di Li, James Green, George Hobbs, Lawrence Toomey, Andrew Cameron, James Dempsey, Jingbo Wang, Jane Kaczmarek, Shi Dai, Lei Zhang, Shen Wang, Weiwei Zhu, Zhichen Pan, Chenchen Miao and Mao Yuan (2019), [Parkes observations for project PX500 semester 2019APRS_25, v1, CSIRO](https://doi.org/10.25919/5da6f31a8ac95), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We grouped, dispersion-corrected and summed frequencies, extracted time windows, estimated timing and simulated controlled shifts. The [published amplitude digitization](../paired_pulses/survey.md) stays in the local cache.
