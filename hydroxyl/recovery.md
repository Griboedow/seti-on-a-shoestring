# A strong line can fill the shortlist with copies of itself

**We recovered 29 of 60 artificial radio signals after searching 59,411 orbits for HD 219134 b.** A search using just the nominal orbit correctly recovered none under the same matching rule. Supplying each true trajectory and frequency raised recovery to 43. The real [five predictions](findings.md) remain unsuccessful.

![Comparison of the three recovery methods and geometry of the 60 selected peaks](recovery.png)

## Why observations on a different date matter

Each run searched 594,169,411 correlated combinations and retained five peaks at least 5 kHz apart. Across twelve runs, 32 of those 60 peaks correctly tracked their injected line. The remaining **28 peaks all shared some of the path of one of the two brightest lines in their group**. Their fitted rest frequencies missed by 5.0–13.5 kHz. The alternative orbits partly compensated for the errors on particular dates. This occurred despite the spacing rule.

Thirteen of these 28 alternatives passed the reserved third pairs on the same eight dates. On the separate June date **all 28 had zero geometric overlap** with the corresponding line. None passed. By comparison, all 32 correctly matched peaks passed the third pairs and 29 also passed in June. A third measurement on familiar dates can reproduce the same ambiguity. A new orbital phase can resolve it. The [peak table](challenge_peaks.csv) identifies every alternative.

The single-orbit search illustrates a different limitation. One of its 60 peaks passed **both** tests even though it overlapped only 20.7% of the injected signal in selection. Its overlap rose to 77.3% in June. It failed the advance matching rule of at least 50% in selection. A passing test alone need not give the right emission frequency or orbit.

## How bright did a line have to be?

The [challenge](recovery_plan.md) used 12 groups of five lines at randomized frequencies and independent circular orbits. The injected power is the sum over the line in units of local channel scatter in each exposure. A moving line can spread over many channels. The numbers below are counts out of 12 at each level.

| Integrated power | Nominal orbit, recovered | Orbit bank, selected correctly | Orbit bank, both checks | True path supplied, both checks |
|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | 0 | 1 |
| 4 | 0 | 0 | 0 | 7 |
| 8 | 0 | 8 | 6 | 11 |
| 16 | 0 | 12 | 11 | 12 |
| 32 | 0 | 12 | 12 | 12 |

At power 4, seven lines passed when their locations were supplied. None made the blind shortlist on the correct track. The weak lines compete with the background and with the aliases of brighter injections. All trials reuse the same measured backgrounds, so these fractions cannot be read as independent observations or an absolute sensitivity limit.

## Reproduction

The [design](https://github.com/Griboedow/seti-on-a-shoestring/blob/175a679/hydroxyl/recovery_plan.md) preceded the full run. Follow the [archive and analysis steps](findings.md) through `python recover.py`. Then run `python losses.py` and `python challenge_plot.py`. The [trial records](recovery.csv) and [counts](challenge_counts.csv) track each injection. The [peak records](challenge_peaks.csv) instead track each selected peak. Each peak is assigned to the line with the largest mean geometric overlap in selection, or the nearest rest frequency if all overlaps are zero. Overlap compares the two swept frequency intervals in each exposure, floored at one channel. It omits the additional smoothing applied to measured power. The code checks the interval calculation against an independent expression and the saved injection table.
