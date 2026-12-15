# Which half of the polarization clock is the boundary?

**Choosing between two phases rescued the strong simulated switches. Neither W3(OH) scan repeated its initial fit.** On new trials at ±90° the corrected receiver acquired 128 of 128 known clocks, up from 51. After rejecting gain changes and short timers it retained 120 of 128. A phase change inside the receiver itself remained indistinguishable from one affecting the two lines.

![Acquisition on simulated map signs versus measured edge contrast on two 2017 scans](phase.png)

## Why the ambiguity arose

The [earlier receiver](../line_polarization/README.md) learned a polarization direction on each line. It compared pairs half a symbol apart, either inside one cell or crossing a boundary. Shifting the origin by half a cell swaps almost all the pairs. The edge matrix reverses sign, and a fitted projection can flip too. Its singular value provides almost no preference between the two clock phases.

The [new method](protocol.md) tries both phases on the acquisition stretch. It picks the one giving the stronger *signed* correlation of complete cells, then fixes the axes, origin and signs. Two extra checks reject short repeating signals and changes correlated with the relative receptor powers. A phase change on one linear receptor alone must leave those powers unchanged. An unknown rotation of the physical axes can limit this test.

## Paired simulated changes

The same new placements on earlier 2016 voltages were given to both receivers. Each entry counts correctly acquired clocks in 64 trials. The final column adds the two extra checks. The chaotic map generates the binary signs. We did not assume chaotic maser emission.

| Signs | Phase change | Original | Choose phase | Final |
|---|---:|---:|---:|---:|
| Chaotic | ±15° | 7 | 10 | 7 |
| Chaotic | ±30° | 21 | 48 | 42 |
| Chaotic | ±60° | 23 | 64 | 59 |
| Chaotic | ±90° | 26 | 64 | 59 |
| Random | ±15° | 2 | 9 | 6 |
| Random | ±30° | 27 | 47 | 42 |
| Random | ±60° | 25 | 64 | 61 |
| Random | ±90° | 25 | 64 | 61 |

With A labels for global sign orientation, the accepted ±90° map trials gave 996 errors in 59,159 later symbols (1.68%). Random signs gave 971 in 59,659 (1.63%). These conditional figures exclude missed clocks. **Ordinary random symbols worked just as well.**

The correction alone recovered 63/64 alternating timers, 63/64 four-step counters, 59/64 gain changes and 39/64 smooth sinusoids. None survived the extra checks. But an instrumental phase switch applied to both lines and controls reproduced exactly the same 61/64 final passes as random signs applied to the lines alone. A weakly polarized control band need not reveal the rotation. A separate polarized reference through the same receiver would help locate the cause. Slipping by a quarter of a symbol in the two later stretches defeated all 64 trials. [Trials](trials.csv) · [Sensitivity](sensitivity.csv).

## Fresh 2017 data

We read 192 previously unused ranges totaling 201,965,568 bytes from GBT scans 59 and 61 separated by 658 s. Each of six stretches provides 2.86 seconds on 1665 and 1667 MHz with simultaneous comparison bands. We [froze both initial fits](forecast.json) before fetching the four later groups. Each scan selected 64 integrations per symbol (22.37 ms) and changed the initial origin by half a cell. It yielded 127 complete symbols per stretch.

| Scan and stretch | Edge contrast | Full-cell correlation | Largest absolute control edge | Shift controls ≥ edge | Final |
|---|---:|---:|---:|---:|---|
| 59 acquisition | 0.121 | 0.188 | 0.028 | Fitted | Fail |
| 59 near | 0.004 | −0.126 | 0.032 | 96/199 | Fail |
| 59 late | 0.009 | 0.019 | 0.039 | 83/199 | Fail |
| 61 acquisition | 0.123 | 0.295 | 0.030 | Fitted | Pass |
| 61 near | −0.011 | 0.025 | 0.024 | 132/199 | Fail |
| 61 late | 0.041 | 0.224 | 0.041 | 12/199 | Fail |

The last comparison looks close at three decimals. The edge was 0.04114, below the 0.08 requirement, and the strongest control was slightly larger. [All cuts](measurements.csv) · [Shift scores](shifts.csv).

**How surprising was the common duration?** In a [diagnostic after the fits](selection.md) we shifted one line and repeated the whole acquisition. The longest width won in 389/399 cases on scan 59 and 383/399 on scan 61. The best initial score equaled or exceeded the actual value in 37 and 31 cases. A long cell leaves fewer independent pairs and permits more origins in this search. The same chosen duration is weak evidence here. [Re-acquisitions](reacquired.csv).

## Replay

Run `python verify.py` offline in the [project environment](../../requirements.txt). It recomputes both fits, later scores, all shift checks and example control trials from the tracked samples. For full replay run `python benchmark.py`, `python observations.py fit check`, `python selection.py`, `python figure.py` and `python verify.py --raw --all-trials`. [Correction lock](design.json) · [Sky inputs](plan.json) · [Acquisition lock](lock.json).
