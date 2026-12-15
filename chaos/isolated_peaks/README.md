# Does higher peak contrast help at Vela?

**Both groups met the intensity requirement. Neither showed the predicted angle rule.** We measured 211 peaks in 128 new rotations of PSR J0835−4510 with the Parkes UWL receiver. A larger fraction of the intensity lay above the local emission than in the [FRB test](../source_phase/README.md), but angles differed more between frequency sets. Even a known rule applied to the estimated narrow contribution was never recovered in 64 placements.

![First accepted Vela rotation with peaks and reference windows, angle differences versus intensity contrast and four-bit word recovery](vela.png)

## Measured opportunities

The [pilot sweep](timing.md) found a strong intensity peak after correcting for the expected interchannel delays. The maxima in three bands from 2.1 to 4 GHz fell within 128 µs of the overall peak. Eleven [later timing pilots](window_plan.md) supported a 35,216 µs reference phase and an approximate 89,397 µs spin interval. We used two windows of 64 subsequent rotations in another file from the same observation. Detected products are sampled every 1 µs. Channel centers span 2276–2332 MHz.

| Measurement | Group A | Group B |
|---|---:|---:|
| Narrow maxima found from intensity | 143 | 146 |
| Accepted peaks / contributing spins | 105 / 52 | 106 / 54 |
| Median width at half prominence | 121 µs | 117 µs |
| Median estimated excess fraction | 35.4% | 38.1% |
| Peaks at or above one quarter | 77 | 94 |
| Median absolute angle difference between frequency sets | 2.58° | 2.42° |
| Signs in agreement / conditional expectation | 64 / 53.46 | 61 / 51.98 |

The [intensity selection](intensity.md) used 96 µs peak windows. Weak power or insufficient reference intensity excluded 13 and 9 peaks. Over 1% endpoint codes in either intensity window excluded 25 and 31. These codes can indicate clipping. Some accepted peaks still contain endpoint values. Removing every event with any endpoint in the intensity or cross products left just 20 and 17, with 11 signs in agreement on each. [Peaks](peaks.csv) · [Coverage](exposure.csv) · [Individual angle offsets](offsets.csv)

A channel's linear polarization was compared with its surrounding emission before combining channels. The two interleaved sets agreed in sign on 61.0% and 57.5% of events, below 70%. Conditional upper tails were 0.0288 and 0.0500, above the 0.01 criterion. The highest one-step accuracy was 60/99, with 59.7% expected from the sign proportions. None of the [forecast directions](directions.csv) met the full rule. These are **instrumental polarization differences**. No absolute calibration or carrier phase is available.

## A known change and a chosen message

With a simulated 12° scale, the two-step [map test](sensitivity.csv) recovered only 11/64 placements when rotating entire peaks and 0/64 when rotating each estimated narrow fraction. Correct sign readings were 93.5% and 81.5% respectively. Both sensitivities fell short of the required 48/64 joint passes. A simple one-step mimic passed the shorter test in 63/64 whole-peak trials. Stronger intensity contrast by itself did not compensate for larger phase variation. The two sources, telescopes and selection methods differ.

We also [transferred five encoders](transfer.md) using the first 104 accepted peaks of each group. Each of the 26 four-event blocks carried all 16 possible simulated messages in separate replays. The receiver knew each estimated rotating fraction and the position of one missing reading.

| Complete words recovered with one loss | A | B |
|---|---:|---:|
| Independent signs | 30.1% | 35.4% |
| Original map | 36.7% | 41.8% |
| Periodic oscillator | 34.1% | 38.2% |
| Cyclic digital encoder | 41.3% | 45.9% |
| Map with parity | 42.2% | 43.0% |

The [parity correction](../word_channel/README.md) gained 5.5 and 1.1 points over the original map. The paired resampling intervals were +1.8 to +9.4 and −4.4 to +6.3 points. The required five-point gain failed in B. Against the periodic oscillator the gains were 8.1 and 4.8 points. Against the cyclic digital encoder they were +1.0 and −2.9. With whole-peak rotation the parity scheme recovered 80.3% and 82.6% with one loss, similar to the cyclic encoder's 80.3% and 83.1%. No comparison met the complete transfer requirement in the individual-fraction model. [Words](words.csv) · [Paired comparisons](comparisons.csv)

## Data and reproduction

Derived from Bailes et al., [Parkes P981, CSIRO](https://doi.org/10.25919/5c7eb4c36b45f), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [survey](survey.md) identifies products, metadata and known uncertainties. We retrieved 1,943,299,024 unique bytes in 183 ranges across files 0 and 1, including required row metadata. We aligned and normalized selected channels, extracted local Stokes sums and simulated polarization changes. [Sweep](pilot_ranges.json) · [Centering](centering.json) · [A](ranges_A.json) · [B](ranges_B.json). Only partial file hashes are available.

Run `python verify.py` offline to audit the [metadata](metadata.npz), [intensity profiles](intensity.npz), [channel sums](linear.npz), [sky forecasts](sky.csv), [simulations](injections.csv) and [word comparisons](blocks.csv). The [selection](selection.json), [event code](cut.json) and [phase plan](phase.json) have local digests. The [angle protocol](protocol.md) gives the background and exposure conditions.

To obtain the raw ranges, run `python ranges.py`, `python pilot.py --fetch` and `python acquire.py`. Then run `python verify.py --raw` to repeat both intensity passes and the polarization reduction from the cache. Use `python figure.py` for the plot. The raw range reader verifies lengths, offsets and saved digests. No full PSRFITS download is needed.
