# Can adjacent words reveal a shutter clock?

**Using all six possible alignments raised recovery from 2/24 to 24/24 on the Kepler simulations. The same receiver recovered only 1/24 on three later TESS sectors.** No stable six-frame boundary appeared in the actual light of MV Lyrae on either telescope.

The [earlier receiver](../mv_gate/README.md) compared the two ends of a proposed word. Its nine mistakes in choosing an initial phase were all off by one frame. A change of bit creates a gap of exactly two source ticks instead of the usual one or three. Seeing that transition requires samples from both words.

## What changed

We now ask how well each complete six-frame window fits each of six possible starting phases. The [angular Gaussian model](https://doi.org/10.1093/biomet/74.3.579) compares the directions of the five successive log increments. It averages over both possible bits on either side of a boundary. This removes the overall size of a fluctuation. The model learns the correlation of the increments from a separate recording. The [protocol](protocol.md) gives the score and clock requirements.

The simpler rank comparison uses no training. Treat a large absolute increment as evidence for a long gap and a small one as evidence for a short gap. Compare all ten pairs of increments inside the five-gap pattern. In the idealized independent-increment calculation the expected contrast versus offset is proportional to 10, 8, 5, 4, 5, 8. Four internal gaps remain in the same word at offset one. Each contributes half weight when paired with a boundary gap. Their six internal pairs and four half-weight pairs give eight. The observed ranks need not follow this model.

## Which clocks were recovered?

| Background and method | Exact first peak | First visit passed at true phase | All three visits and both reductions passed |
|---|---:|---:|---:|
| Kepler, earlier endpoint score | 15/24 | 2/24 | 2/24 |
| Kepler, angular | 24/24 | 24/24 | 24/24 |
| Kepler, ranks | 24/24 | 23/24 | 23/24 |
| TESS, angular | 12/24 | 3/24 | 1/24 |
| TESS, ranks | 10/24 | 1/24 | 0/24 |

These are full-contrast simulations. At half contrast the angular receiver recovered 4/24 clocks on Kepler and zero on TESS. At quarter contrast neither receiver recovered a clock. No three-visit false passes occurred with zero contrast, independent frame choices, repeated constant choices or a phase reset in each chunk.

The [Kepler development runs](development.csv) reuse the same source intervals, masks and 24 messages as before. Both the score and the exposure requirement changed. The new test needs six consecutive frames and compares all hypotheses on those same readings. The old one needed eleven frames. The 22 extra recoveries cannot all be attributed to one change. The [TESS validation runs](validation.csv) used fresh source measurements and messages. All simulations share backgrounds within each telescope.

## Independent observations

The [earlier sectors](early.csv) trained the TESS reader in sector 40 and selected one source tick in sector 41 by known-boundary accuracy. The three eligible tick sizes were 20, 40 and **60 seconds**. Their worse-reduction accuracies were 71.0%, 76.7% and 77.7%. Only 192 full blocks survived at 120 s, below the required 200. We [fixed the choice](choice_lock.json) before opening [sectors 53–55](later.csv). Each TESS output frame therefore integrates two minutes and each word lasts twelve minutes.

| TESS sector | Complete blocks | Known boundaries, SAP / corrected | Angular SAP peak | Rank at first phase |
|---|---:|---:|---:|---:|
| 53 | 1,086 | 65.2% / 65.2% | 3 | 0.162 after selection |
| 54 | 1,421 | 67.8% / 67.6% | 5 | 0.546 |
| 55 | 1,334 | 67.6% / 67.8% | 4 | 0.253 |

All three [known-boundary checks](confirmation.csv) missed 80%. The [native TESS results](tess.csv) use the measured intensity averaged over both halves. Both halves are resolved in the archive and each must be present. The observed phase measures a pattern in brightness, not the optical field phase. The [Kepler reanalysis](kepler.csv) preferred 0, 5 and 3 for MV Lyrae in SAP, with ranks 0.611, 0.340 and 0.463 at the initial phase. The two comparison stars also failed. Kepler's simulated output cadence remains twice the native search cadence.

TESS had too little sensitivity to exclude the proposed clock. A search using the resolved halves could place a different constraint on shutters that directly attenuate the light. The test covers a single clock on each telescope's sampling grid. Ordinary correlations suffice for the rank receiver. Neither clock test establishes deterministic chaos or an external message.

## Replay

From this directory run `python verify.py` for a fast offline check. It tests the 24 clock templates, the six ideal rank expectations, independent Gaussian scoring and chunk rolls, the width selection, the three new TESS observations and an exact injected recovery. `python verify.py --all` recomputes all runs on both telescopes. Add `--raw` to check every 20 s measurement against the five cached FITS files, or `--fetch` to retrieve missing products. The previous [Kepler audit](../mv_gate/README.md) covers its inputs.

The [design](plan.json), [selection](choice_lock.json) and [validation](results_lock.json) record the computational sequence. Each [early](early.npz) and [later](later.npz) array stores SAP then PDCSAP by sector number. The corresponding CSV lists cadence origins, file digests and public URLs. This study uses data from the NASA TESS mission, funded by the NASA Science Mission Directorate and obtained via the MAST public archive.
