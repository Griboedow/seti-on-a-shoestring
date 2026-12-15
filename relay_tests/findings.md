# What could the four-time Kepler test recover?

**With a 300 ppm beam recurring at the predicted geometry, 77 of 96 injected systems passed the early cuts. At 100 ppm only 26 passed.** This audit measures a filter's sensitivity on real early photometry. It makes no claim of detecting a beam. The [audit plan](protocol.md) was [published](https://github.com/Griboedow/seti-on-a-shoestring/commit/175a679) while Q0–8 were arriving and before this analysis opened any of those light curves. The audit used only Q0–8.

![Control losses near integer period ratios, synthetic clock tests, relative background and injection sensitivity](sensitivity.png)

## Geometry can remove a real interaction

The [survey](../relay/protocol.md) tests the directed beam from A to B only when B is nearer, the ray toward Earth misses B's disk and the line of sight lies within 2° of the link. Both projected centers must clear the stellar disk. Thus a perfect occultation is excluded. We [verified](checks.json) the survey's projected coordinates with independent three-dimensional rotation matrices and an angular cone test. All 403,968 simulated exposure weights agreed. Opposite directions never lit up at the same instant.

For each usable exposure the four-time difference D subtracts two controls displaced by the separate planetary periods, then adds a control displaced by both. For beam weight w the geometric gain is the weighted sum of D(w) divided by the sum of usable w². A value of one preserves the direct numerator. A stronger final corner can push the gain above one. The noise also changes.

Of 1,578 directions at 357 stars, 129 had no predicted beam on the available quarter grids, another 23 lost all weight after masking or control requirements, and 993 ultimately passed the [early coverage cuts](coverage.csv) at 262 stars. Within the eligible sample the direct mask retained a median 78% of geometric squared weight. Requiring all four times retained a median 63% of the direct weight, leaving 49% of the starting weight overall. These are medians of separate ratios.

| Distance of longer / shorter period ratio from an integer | Eligible directions / total | Median gain | Median relative S/N in white noise |
|---|---:|---:|---:|
| Below 0.01 cycle | 13 / 22 | 0.084 | 0.090 |
| 0.01 to below 0.05 | 72 / 106 | 0.783 | 0.395 |
| 0.05 or more | 908 / 1,450 | 1.000 | 0.435 |
| All | 993 / 1,578 | 1.000 | 0.432 |

All 13 eligible directions nearest integers lost over half the direct numerator. These directions involve just eight stars. Kepler-342 e to d is an extreme example. The period ratio is 23.99776 and the gain is only 0.0016. The 96-host injection subset happens to contain just one direction in this closest bin, so its recovery rates largely describe less commensurate pairs.

When the longer period is an integer multiple of the shorter, shifting by that longer period repeats **both phases**. The two positive terms then cancel the two negative terms at exact continuous times. In the [synthetic period test](periods.csv) we shifted only the longer clock, tied the phase at BKJD 400, recalculated its orbital radius and retained the real cadence mask. We evaluated each valid sign both at the exact shifted orbital times and via the survey's interpolation. At exact integer ratios, 84 of 96 systems had nonzero usable weight. Every one cancelled exactly at continuous times. Interpolation alone left a median gain of 0.019. Moving the period ratio away from the integer by 0.002, 0.01, 0.05 and 0.25 cycles gave median gains of 0.044, 0.264, 0.869 and 1.000 among systems with nonzero weight. This experiment leaves the catalogue ephemerides unchanged.

We propagated each interpolation coefficient back to its original flux sample, adding repeated use of the same datum before computing the noise. If h is this coefficient vector, independent unit-variance noise has standard deviation ‖h‖. An [8,192-draw check](checks.json) gave 1.010 times the prediction. The ideal S/N relative to using the beam alone is h·w / (‖h‖ ‖w_direct‖), where the direct norm includes good original samples without requiring shifted controls. This independent-noise benchmark excludes detrending and stellar variability.

## Added light on real early noise

The [96 test hosts](sample.csv) and one eligible direction per host were chosen by SHA-256 of catalogue IDs after the coverage cuts. The ordinary scores never entered selection. We injected light before the survey's median filter, normalization, clipping and four-time subtraction, starting from archived PDC-SAP photometry. This tests the analysis downstream of Kepler processing. It cannot measure losses in the mission pipeline, within pixels or due to the telescope aperture.

At full visibility the signal is a fixed fraction of the median good quarter flux. We reran 9,999 rotations per injection and required a one-sided rank ≤0.005, positive direct sum and contrast, and a positive contrast in at least four quarters. This is the survey's validation rule applied to Q0–8 in isolation. Passing does not imply a source would reach the top ten in a noisy survey or repeat later.

| Peak addition | Passing / 96 | Lowest background quartile / 24 | Highest background quartile / 24 | Median increase in standardized score |
|---|---:|---:|---:|---:|
| 30 ppm | 2 | 2 | 0 | 0.45 |
| 100 ppm | 26 | 14 | 1 | 1.54 |
| 300 ppm | 77 | 23 | 14 | 4.53 |
| 1,000 ppm | 96 | 24 | 24 | 12.18 |

The [background groups](quartiles.csv) use the ratio of summed sky background to aperture flux in the [Kepler data products](https://archive.stsci.edu/kepler/manuals/KDMC-10008-004-Archive_Manual.pdf). Their median ratios were 0.017 and 0.107. The corresponding robust noise levels were 102 and 483 ppm. For the lowest and highest **noise** quartiles the 100 ppm injection succeeded at 15/24 and 0/24 stars. Brightness, blending, stellar variability, coverage and sky background can covary, so these differences do not isolate a causal background effect.

At 100 ppm the median linear gain was 0.987. After the one-day running median it fell to 0.722, then to 0.719 after normalization and clipping. The [1,000 ppm injections](sensitivity.csv) had median gains of 0.795 after median subtraction and 0.666 after normalization and clipping. A stronger signal can still be easier to detect despite losing a larger fraction of its amplitude. As an exploratory diagnostic, we measured what fraction of usable squared weight fell where the running median of the masked beam alone was positive. Comparing the lowest and highest quarters of that fraction, median post-filter gain at 100 ppm dropped from 0.86 to 0.55.

## Pointing, ephemeris and duty cycle

The remaining tests keep the original search direction fixed. Each star gets a reference amplitude of six times its median robust fractional noise times ‖h‖ divided by the usable sum of w². This would give S/N six under independent uniform noise if only the direct beam contributed. The same peak flux is used for the alternatives at that star.

Across hosts the median reference peak was 235 ppm and the central 68% interval was 122–435 ppm. Conditioning on the noise and geometry in this way gave the same 19/24 recoveries in the low and high background groups.

| Change to the injected beam only | Passing |
|---|---:|
| Nominal, 2° half-angle | 74 / 96 |
| Half-angle 0.5°, 1° or 4° | 1, 14 or 53 / 96 |
| Reverse transmitter and receiver | 0 / 96 |
| Rotate the receiver node by +2° or −2° | 59 / 96 in each case |
| Flip the receiver's impact sign or change its magnitude by 0.15 stellar radii | 68 / 96 in each case |
| Receiver late by 10 or 30 minutes | 70 or 65 / 96 |
| Receiver delay growing from 0 to 30 minutes | 69 / 96 |
| Sinusoidal timing shift of 30 minutes over 150 days | 67 / 96 |
| Include light time for both orbits | 74 / 96 |
| Integrate the true beam over 45 substeps instead of nine | 73 / 96 |
| Emit during a random 25% of alignment episodes | 16 / 384 trials at 96 stars |

A 0.5° beam never illuminated a good sample at 29 stars. At another six it missed every usable direct window. A 4° beam sometimes illuminated the controls or occupied enough of the median window to be partly removed. The median linear response for this broad beam was 0.986 while the full response was 0.513.

The angle tests hold the on-axis flux constant. For a fixed total emitted power a narrower beam would also be brighter on axis. [Kepler mutual inclinations](https://arxiv.org/abs/1202.6328) motivate degree-scale orientation tests. A node offset alone is a different quantity. [Timing variations in Kepler](https://arxiv.org/abs/1606.01744) motivate the clock tests. We imposed illustrative errors without fitting individual systems.

The finite light-time test evaluated both projected orbits at emission times corrected by (z − z_transit) R_star / c, using the given transit times as arrival-time anchors. This first-order line-of-sight correction neglects the small extra travel path of an off-axis ray. The 25% duty experiment independently retains whole six-hour-separated episodes on the unmasked grid. Four trials at each star are averaged before combining stars.

Neither the unmodified data nor an additive sum of two independent orbital cosines passed at any of the 96 stars. The latter changed the standardized score by a median of 0.004. These controls check specific failure modes. They cannot establish a rare-event false-positive rate or exclude spot evolution, imperfect transit masks, dynamical interactions and instrument artifacts.

## Reproduction

The audit has no downloader. Use the [survey's early cache](../relay/README.md) with its Q0–8 files, the [early-file manifest](../relay/early_files.csv), the committed catalogue and the same model. Use Python with NumPy, pandas and Matplotlib. Run inside this folder.

~~~sh
python verify.py
python geometry.py
python injections.py
python summarize.py
python plot.py
~~~

[Geometry](geometry.csv) includes all directed pairs. [Detuned periods](detuning.csv) and [individual injections](injections.csv) retain each selected host. In the injection table, isolated and linear are the direct and four-time responses before filtering, normalized to an equally bright nominal beam in the direct numerator. The after_median field uses the original scales without clipping. Net is the change in the complete numerator after normalization and clipping, in the same units. Delta_z is the paired change in the rotation-standardized statistic. A blank denominator indicates no injected power or a diagnostic not run for that scenario.
