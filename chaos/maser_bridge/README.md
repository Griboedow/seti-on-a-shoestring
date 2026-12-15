# Does the same phase relation hold within separate W75N scans?

**No sky record passed.** The measured polarization passed both local continuity tests almost perfectly, but the phase barely changed and the two stations assigned the same sign on only 34/63 early and 32/63 late packets. A programmed rotation could imitate the first continuity test. Testing the second increment rejected that imitation in all 64 replays.

This [targeted revisit](protocol.md) uses the [same W75N measurements](../maser_gap/data.md) from Jodrell Bank and Westerbork on 8 June 2006. Both observe one 1665 MHz OH feature in the same European VLBI Network experiment. The [earlier study](../maser_gap/README.md) had tested local displacement at each scan's own origin. Here we retain a single 4 s clock and carry an early estimate of the phase increment into two later scans.

## What the gaps permit

Ticks 0, 351, 530 and 700 each begin 128 recorded integrations. The first is 02:53:20.125 UTC. Tick 530 starts the later interval. We never move data across gaps. The [receiver](../gap_bridge/README.md) reads positions 0, 1 and 3 of a four-tick packet. It tests a shared ±π/32 kick in the relative phase of circular feed components, equivalent to ±2.8125° of ideal polarization position angle. Constant phase and fixed local slope can be unknown.

| [Support](coverage.csv), early / late | Packets | Adjacent pairs | Lag 2 | Lag 31 | Fourth read present |
|---|---:|---:|---:|---:|---:|
| Station products | 63 / 63 | 61 / 61 | 59 / 59 | 1 / 21 | 63 / 63 |
| Interferometric proxies and matched stations | 32 / 32 | 31 / 31 | 30 / 30 | 1 / 1 | 0 / 0 |

The [baseline products](../maser_gap/orientation.md) had already lost position 2 on each local grid. In scans D and E those missing samples coincide with required positions on the global grid. Only C and F supply complete proxy packets. On those times we also tested the original station measurements directly. In the later interval the [RMS discrepancies](paired.csv) between the two methods were 0.42–0.56° for the first increment and 0.67–0.85° for the second. They share the telescopes and correlator.

On adjacent packets the first increment B should cluster around an angle μ fitted early for each station. The second, F, should cluster around 3μ. Both late cosine projections on the sky exceeded 0.999. The concentration of the first single-tick phase change also exceeded 0.999 against a maximum of 0.45. No comparison frequency passed. **The observations cannot establish continuity through the gaps.** Applying separate constant phase offsets to every scan left every decision unchanged. There are too few lag-31 pairs to apply that veto.

**Geometry correction.** The third FITS part advances the stored Greenwich sidereal angle by a day while retaining the first part's reference date. The original [plan](protocol.md) applied that advance twice. A [date-based calculation](verify.py) places the change of twice the parallactic angle at Jodrell Bank at approximately 0.064–0.109° per tick, with less than 0.42° variation in the nine-step term. This replaces the earlier descriptive estimate. No scores used the estimate or a field-rotation correction.

## What could the receiver distinguish?

| [Inserted trajectory](trials.csv) | Basic, stations | Primary, stations | Primary, matched | Primary, proxy |
|---|---:|---:|---:|---:|
| Shared random commands | 64/64 | 64/64 | 64/64 | 64/64 |
| Passive double input | 0/64 | 0/64 | 0/64 | 0/64 |
| Scheduled rotation | 64/64 | 0/64 | 0/64 | 0/64 |
| New state every packet | 0/64 | 0/64 | 0/64 | 0/64 |
| Two-packet carrier | 11/64 | 0/64 | 0/64 | 0/64 |
| 31-packet carrier | 64/64 | 64/64 | 64/64 | 64/64 |
| Alternating commands | 64/64 | 64/64 | 64/64 | 64/64 |
| One numerical pump path | 1/1 | 1/1 | 1/1 | 1/1 |

The scheduled rotation's late [median projections](scores.csv) were 0.980 on B and 0.161 on F. The primary rule requires both to reach 0.70 and tests an extra fourth harmonic. Repeated commands or a periodic carrier could still pass. The optional fourth read alone even accepted unrelated commands in 64/64 station trials. Nothing here identifies chaos or fresh information.

These replays rotate the whole measured polarization including its noise. The timing and kick scale are supplied. All placements reuse one observation. The off-line triplets share the receiver and can contain other emission. There is no independent sky exposure or absolute electric-field phase.

Run `python -B verify.py` with NumPy to regenerate the scores from the [locked sibling inputs](plan.json), check [output hashes](result_lock.json), cross-check the physical time grid, verify phasor products and repeat every trial after blanking the third slots or changing the scan phase offsets. `python -B study.py --create` writes missing tables. No additional downloads are needed.
