# Can a perfectly random sign stream hide a predictable phase?

**Yes, exactly, in this model.** Set x′ = 1 − 2x² and transmit the phase 90° × x. With the invariant initial distribution, every particular n-sign word occurs with probability 2⁻ⁿ. No sign-only observation can distinguish this ideal process from independent fair bits. But a noiseless phase magnitude below 63.64° predicts a positive next sign. The [inverse-branch proof](protocol.md) gives the exact threshold and assumptions.

![Map showing where the next phase is positive and forecast accuracy for an ideal reader and real pulse echoes](angles.png)

An ordinary stochastic encoder can also arrange its magnitude according to the **next** bit. This [one-step mimic](dynamics.py) gets every one-step sign right under ideal measurement, yet only 50.5% two steps ahead. The map gets both right every time. Any finite set of such rules can still be imitated by a purpose-built process.

## What could be read from measured pulses?

We used the [same eight bands and 740 nonpilot events](../band_diversity/README.md) from Arecibo. Each prediction uses four bands and is checked in the other four. Symbols follow the surviving nonpilot pulses, resetting at each 32-event frame. Reproducing that timing would require the sender and receiver to agree on which pulses count.

* On the [unmodified observations](sky.csv), one-step predictions gave 166/349 and 167/349 on MJD 58245 and 168/353 and 182/353 on MJD 58298. Two-step accuracy ranged from 50.9% to 57.0%. The zero-lag imaginary signs agreed on 56.8% and 51.1% of events. No direction met the fixed criteria.
* In the [artificial replays](summary.csv), an ideal map passed both dates and both directions in 32/32 placements at each horizon. After rotating the measured tails by the very same phases, one-step accuracy averaged 56.1% and two-step accuracy 52.8%. **Zero of 32 passed at either horizon.** The one-step mimic gave 55.5% and 51.5%. Independent angles, binary signs alone and a fixed alternating sequence also failed. All placements reuse the measured data. The alternating control repeats a single alignment.
* This receiver **lacks demonstrated sensitivity** to the injected phase rule. Failure to see it in the pulsar cannot exclude its use. A measurement of the full phase, a reliable clock and a sufficiently clean path are separate requirements. Rotating a recorded tail also rotates its noise. A common rotation at the source cancels in the [relative phase](../path_geometry/README.md).

## What would it take to send a chosen word?

Select an initial angle inside the interval whose successive signs spell that word. The best symmetric tolerance about the angular center equals half the width of that interval. Depending on the word, the [eight-bit tolerance](tolerance.csv) ranges from 0.00339° to 0.552°. For sixteen bits it falls to **0.0000000517° to 0.00216°**. These bounds concern the initial phase at the sender under perfect autonomous evolution. They say nothing about the energy to set that angle. Short words with frequent resets ease initial precision but require more control operations.

## Reproduction

Run `python verify.py` offline to enumerate all 65,536 sixteen-bit words, check the exact bounds, reproduce [all forecasts](trials.csv) and independently count hits from angle thresholds. `python experiment.py` replays the [locked procedure](plan.json) on the [pinned projections](sources.json). `python figure.py` redraws the plot. The two forecast directions and overlapping windows share data.

The measured projections derive from Nikhil Mahajan, [PSR B1937+21 Giant Pulse Baseband Data Release, v1](https://doi.org/10.5281/zenodo.7901384), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We combined interleaved bands, calculated relative phases and applied synthetic state sequences.
