# Can two measurements agree on both a phase grid and its symbols?

**No sky pair acquired a common grid. The same test missed every full rotation replay on the measured backgrounds.** This result tells us that the receiver needs better reference information before it can meaningfully restrict the model. We tested that need by replacing or shrinking the measured phase fluctuations.

The [proposed receiver](../sector_reference/README.md) exploits a relation between fractional angles one and two steps apart. Each measurement estimates its own origin without supplied symbols. Requiring agreement on the sector choices as well should reject signals confined to a single sector. The [procedure](protocol.md) fixes the order search, the two projections and the tests on the remaining 60% of each visit.

We used the complex quantities from the [prior survey](../repeat_sky/README.md), before reducing them to signs. The two measurements use different frequencies or detectors, with no independent telescope. W3(OH) supplies a relative spectral phase from two feeds, the burst gives twice the linear polarization angle, and the X-ray sources give the phase of a pulse profile. The [observed outcomes](observed.csv) cover 13 visits or stretches. None of the fifteen orders passed the first angular checks in both readings on any visit. No test links phase across gaps. The [individual measurements](detail.csv) retain each stage and control.

## Which perturbations could we have seen?

Each cell gives the number of exact-order recoveries out of 24 trials for **2 / 4 / 8** sectors. Every trial required agreement across all visits for its target.

| Target and samples | Ideal signal, 1° errors | Quarter residual | Full measured residual | Deterministic counter, 1° errors |
|---|---:|---:|---:|---:|
| W3(OH), 228–252 integrations | 12 / 12 / 6 | 7 / 0 / 0 | 0 / 0 / 0 | 24 / 24 / 12 |
| FRB 20220912A, 1,875 per burst | 24 / 24 / 24 | 0 / 0 / 0 | 0 / 0 / 0 | 24 / 24 / 24 |
| Her X-1, 144–159 spins | 0 / 2 / 1 | 0 / 0 / 0 | 0 / 0 / 0 | 21 / 17 / 3 |
| Cen X-3, 118–136 spins | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 4 / 3 / 1 |

The full replay rotates every measured phasor, including noise. The quarter replay shrinks its wrapped angular deviation from the visit mean. The ideal replacement retains the sampling but substitutes the entire angle. This ignores how natural modulation changes intrinsic flux, exposure, timing and noise. The short X-ray stretches split into groups as small as 23 spins. Requiring a dispersed set of angles in every group can reject even ideal trajectories.

The [counterexamples](summary.csv) are informative. On the bursts, synthetic doubling with only one sector occupied passed both angular tests in all 24 trials at four sectors. The symbol comparison rejected all of them. When both readings had different label sequences, the comparison also rejected them. Independent fractional phases with a common sector sequence never passed. Yet a repeating 31-step table with a counter in place of a message passed all 24 trials. The test can recognize common changes in the two measurements while remaining unable to identify the generator or the purpose of the changes.

## Reproduction

Run `python verify.py` offline to recompute the [sky and control statistics](visits.csv), check labels directly and audit the [trial table](placements.csv). Run `python verify.py --all` to regenerate all 2,016 trials. The [input hashes](plan.json) and [output hashes](signals_lock.json) are local records. The [W3 OH](../maser_phase_control/README.md), [Nançay](../source_phase/README.md) and [NICER](../spin_harmonics/README.md) analyses describe the original sources and preparation. The Nançay reduction uses D. M. Hewitt et al., [FRB 20220912A data](https://doi.org/10.5281/zenodo.10552561), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We computed new angular moments and simulated sector choices on those sums.
