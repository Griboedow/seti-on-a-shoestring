# An unknown radio clock in eight stellar directions

**A 9.09 ms delay appeared in several directions, more often in the comparisons than on target.** None of eight fixed predictions passed on fresh samples. All eight stars had sufficient coverage. The most useful outcome was recognizing a shared pattern that could masquerade as a changing sequence of copies.

## What repeated

Six of the eight [discovery choices](forecast.csv) landed in two overlapping 5.86 MHz intervals. HIP 9094 and GJ 180 (HIP 22762) both selected a half-duration of 26 samples, or 9.08766 ms, in adjacent tiles. We fixed a [secondary check](interference_plan.md) at those settings after seeing discovery and before viewing the follow-up scores. The high-time download had already begun.

![Rank of the 26-sample clock in all six scans of each star at both frequencies](shared_clock.png)

In the [new times](shared_clock.csv) the upper tile put this clock in the top percentile in **16 of 24 comparisons** spanning seven stellar sequences, against 6 of 24 target visits. The lower tile gave 13 versus 7. These counts overlap in time and frequency. At GJ 180, the target statistic ranked 202nd of 49,538 cells and the comparison ranked **fifth**. Only one of its three visits beat the comparison. The [previous GJ 180 test](../gj180_plan.md) concerned a different frequency and delay.

The same feature appearing in unrelated directions is consistent with shared interference. [NRAO](https://science.nrao.edu/facilities/vla/observing/RFI/crosscorr/lband/index) notes satellite interference here, and a [2016 FCC order](https://docs.fcc.gov/public/attachments/DA-16-379A1.pdf) covers downlinks in the 1,525–1,559 MHz band. Neither fact identifies the source. A high score is a feature of the measured intensity. It does not establish a transmitter clock, a chaotic generator or a decoded message.

## What the search assumed

The [protocol](protocol.md) allows an unknown waveform and starting phase, but assumes a new reference followed by a copy, with a stable half-duration. For each trial we measure how the similarity to a delayed copy changes over the predicted frame cycle. We ask for a peak near the copy delay, a weaker match a full cycle later and persistence in the target direction.

- **Sample.** These eight [Green Bank sequences](schedule.csv) had sufficient coverage in the earlier [pilot](../findings.md) and [extension](../extension/README.md). Each contains three target visits interleaved with three other directions. The original measurements guided the design. We [locked the choices](lock.json) before retrieving [four new blocks per scan](new_manifest.csv) from [Breakthrough Listen](https://seti.berkeley.edu/opendata/). This adds 68.72 seconds on target plus equal control time. The blocks share dates, equipment and pointings with discovery.
- **Search cost.** Each field had 799 clocks from 2.097 to 22.370 ms and 63 overlapping frequency tiles, or 50,337 coordinates. The grid keeps the nearest trial within 0.125 sample and 0.125 cycle of accumulated phase over 1,920 samples. We interpolated the lag linearly and fitted no new clock in validation. All [original tiles](old_coverage.csv) were usable. One of 504 [validation tiles](new_coverage.csv) was lost across the eight fields.
- **Controls.** We required all three positive target wins, strong target and contrast ranks and a weak comparison rank. [No prediction](validation.csv) achieved more than one positive win. The [per-scan scores](directions.csv) include neighbouring tiles. The ranking cuts charge for eight forecasts. They do not give calibrated probabilities.
- **Reselection.** We reran discovery under each of eight possible swaps of the three target/comparison labels per star, retaining the assignments in validation. For [16,604,416 of 16,777,216 joint assignments](swaps.json) the strongest held-out score matched or exceeded that of the real labels. This 98.97% is an exact count for that diagnostic. The real maximum was already negative. Pointing order, changing interference and prior field selection limit exchangeability.

## Can the receiver find a clock between samples?

We integrated rectangular chips over the finite sample duration with random fractional phase. The [injections](trials.csv) include old tile boundaries and both ends of the band. Each row below has 64 placements, 63 usable. Signal strength is in local rms units before integration. Signals were added to normalized tile envelopes, with half amplitude in the two overlapping neighbours where present.

| Injected pattern | Nearest clock and tile supplied | Blind recovery at the injected location |
|---|---:|---:|
| Changing tent-map pairs, 0.5 rms | 31 | 29 |
| Changing tent-map pairs, 1 rms | 52 | 55 |
| Ordinary noise copied once, 1 rms | 52 | 54 |
| Unpaired noise, 1 rms | 0 | 0 |
| Pairs in both directions, 1 rms | 0 | 0 |
| Half-duration 1% longer in validation, 1 rms | 31 | 33 |

The [fixed receiver](recovery.csv) uses the nearest grid coordinate. The blind receiver can choose a slightly different template within the declared localization tolerance, so it can win a few more trials. At 1 rms the search recovered copied noise almost as often as copied chaos. The receiver recognizes **framing**. It cannot infer which process supplied the changing reference. Timing changes also matter. The 1% shift is a stress test, not a velocity estimate. These simulations reuse backgrounds, omit the raw digitizer and assume broad emission within a tile. They give no bound on rare transmissions, field phase, other frame structures or emitted power.

## Replay

From this directory use the repository environment. Run `python test_bank.py` for synthetic timing, interpolation, counting and boundary tests, then `python verify.py` for offline checks on the archived results. For a full replay run the following in sequence.

```sh
python search.py discover
python search.py fetch
python search.py validate
python interference.py
python recovery.py
python figure.py
```

The discovery command reuses original arrays with matching digests or requests just their chunks. The fetch command checks the local lock before reading new ranges. The lock protects reproducibility and has no independent timestamp. The archive index supplies upstream checksums. SHA-256 values refer to extracted arrays. Tiny floating-point differences can occur between numerical libraries.
