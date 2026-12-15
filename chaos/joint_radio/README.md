# Can one radio signal repeat a clock, a nonlinear law and a code?

**No sequence passed all three tests.** Twenty frequency tiles had a strong, consistent clock on all three visits to a target. Every one failed the comparison-direction check at least once. At 1,542.66 MHz, all 33 later target measurements with a strong peak near 4.615 ms had strong power at the same frequency in the paired comparison. A known satellite frame duration fits that clock.

## What was measured

We used [Green Bank observations](selection.md) of 20 stars in 28 groups of six scans. Each target visit was followed by a comparison pointing. The first pair reused earlier samples. For the other four scans per group we fetched [112 new sets of time blocks](manifest.csv). These add **160.35 seconds on target** and the same comparison time before masking. The dates and instruments are shared with the earlier studies.

The [receiver](receiver.py) tests a specific possible intensity alphabet. A level above or below the local centre carries a bit. Its absolute distance from the centre follows an unknown nonlinear rule. A regular clock and a parity check across adjacent bits could help another receiver identify symbol boundaries and detect errors. This model does not require the field phase. A sign change of the underlying radio field alone is invisible here.

- Find the strongest clock for changes in power, from 2.097 to 5.592 ms per symbol. Estimate timing separately on each target visit. Require agreement within 0.3%, strong peaks and more than twice the power measured at the same rate in the adjacent comparison pointing.
- Learn a nonlinear correction to a two-lag linear predictor on two discovery windows. Require improvement over both linear and reversed-time controls on the remaining discovery data and on both later visits.
- Learn a block length of five to nine bits and odd or even parity from the same training windows. Retain the width and parity, allowing new word alignment. Require at most 10% violations and a reasonably balanced bit stream in each test partition.

The [protocol](protocol.md) gives prior work and thresholds. After raw acquisition, we [locked](lock.json) the [first-pair measurements](forecast.csv), [model coefficients](models.json) and analysis code before reducing the new samples. The lock has no independent timestamp. The three tests share data.

## Results

Each six-scan sequence contributed 32 disjoint frequency tiles, 5.86 MHz wide. Of 896 sequence–tile combinations, 824 had discovery coverage and 756 had [all required measurements](validation.csv), spanning all 20 stars. The discovery holdout alone gave 21 clocks after the comparison cut, zero nonlinear matches and two parity matches. We scored [later visits](visits.csv) for every available model, including failures at discovery. No individual gate passed across all three visits. These are repeated measurements of overlapping sky directions, not 756 independent stars.

The [secondary check](frame_plan.md) used the 120/26 ms frame specified in [ETSI GMR-2, pages 14 and 18](https://www.etsi.org/deliver/etsi_ts/101300_101399/1013770501/01.01.01_60/ts_1013770501v010101p.pdf). Its forward band spans 1,525–1,559 MHz. We selected this test after discovery while validation was running, before viewing its scores.

| Tile centre | Evaluable later visits | Strong target peak within 0.1% of the frame | Also strong in the comparison |
|---|---:|---:|---:|
| 1,548.52 MHz | 55 | 0 | 0 |
| 1,542.66 MHz | 53 | 33 | 33 |
| 1,536.80 MHz | 54 | 17 | 11 |

Those 33 target peaks span 18 stars and have median period **4.61532 ms**. The comparison statistic evaluates power at the paired target's measured rate. This is compatible with ordinary interference. It identifies neither a particular spacecraft nor a decoded protocol. The [previous 9.09 ms result](../blind_radio/README.md) measured a copy delay, a different observable.

## Would the search notice a coded signal?

We [integrated simulated held levels](simulate.py) over the sample intervals and added them to actual reduced backgrounds. Each row has 112 placements. The same 91 had usable coverage in each row. Signal strength is in units of local rms before integration. No period, map parameter, width, parity or phase was supplied to the receiver.

| Injection | Clock passes | Law passes | Parity passes | All three |
|---|---:|---:|---:|---:|
| Coded tent at 1 rms | 87 | 3 | 1 | 1 |
| Coded tent at 2 rms | 91 | 70 | 66 | 59 |
| Coded tent at 4 rms | 91 | 90 | 91 | 90 |
| Tent without parity at 4 rms | 91 | 90 | 0 | 0 |
| Independent magnitudes with parity at 4 rms | 91 | 0 | 91 | 0 |
| Sinusoid at 4 rms | 34 | 0 | 38 | 0 |
| Coded tent in both directions at 4 rms | 0 | 90 | 91 | 0 |
| Coded tent with a 1% period change at 4 rms | 0 | 90 | 91 | 0 |

All joint successes also recovered the correct period, width and parity. [Counts](recovery.csv) · [All 896 simulations](trials.csv). The sinusoid illustrates accidental parity matches. The full search often loses genuine injections at unit strength even when their clocks are visible. A clock drifting between visits can trigger rejection despite strong prediction and parity scores. The simulations bypass the raw digitizer, radio propagation and masking. These results cannot bound transmitter power, prove chaos or infer intent.

## Replay

From this directory use the [project environment](../../requirements.txt). Run `python verify.py` offline to audit the saved decisions, sample overlap, gate counts, parity alignment and a synthetic receiver example. Full replay needs public archive access.

```sh
python inputs.py
python search.py forecast
python search.py validate
python simulate.py
python verify.py
```

The input script uses the [pilot](../archive.csv) and [extension](../extension/archive.csv) URLs, reuses original windows only with verified hashes, and caches new data in ignored scratch space. The calibration checks the [reduction digests](reductions.csv). Exact forecast file checks can be sensitive to numerical-library versions. As with other repeated-waveform tests, a genuine detection would require independent sky localization and an assessment against many other sources.
