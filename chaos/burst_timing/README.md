# Can small delays carry bits between irregular bursts?

**No timing rule transferred across the observations.** We examined 3,056 catalogue entries for FRB 20220912A and FRB 20240114A from four telescopes. After timing checks and grouping, 630 pairs of consecutive waits set the predictions and 1,107 tested them. All four validation samples failed. A revised receiver also failed on 509 held-out pairs from an earlier FAST archive of FRB 121102.

The [hypothesis](protocol.md) assumes a source already produces bright, irregular pulses. A hypothetical controller could wait briefly for one of two release times determined by the previous gap. This could be attractive if delaying emission costs far less than generating an extra pulse. The controller needs precise relative timing. The receiver needs neither a flux calibration nor an absolute radio phase. Whether an astrophysical engine can be steered this way is unknown.

**The first detector fooled itself in every single-slot control.** A timing rule with no payload looked like two equally populated choices when measured at half its true scale. The [revised detector](extension.md) reserved a third slot to test for a missing choice. It rejected this particular imitation in 60/60 new trials. Other physical mechanisms could also suppress a slot.

![Phase histograms show a single slot imitating a binary signal, how a reserved slot exposes it, and examples of measured burst times.](slots.png)

**Detection and reading a message have different tolerances.** At 2 ms rms timestamp error with 20% of events randomly lost, the revised detector still recognized every simulated transmission on the two new cadences. Only 47% and 40% of transmitted bits were read correctly with their actual two preceding pulses. A missed event can create a plausible, wrongly aligned symbol. No observed sequence was decoded.

[Measurements and limitations](methods.md) · [Discovery lock](lock.json) · [Validation](validation.csv) · [Revised archival check](archival_check.csv) · [Symbol accounting](symbols.csv)

Run `python -B verify.py` offline to check the stored inputs, fits, controls and representative simulations. [Full rebuild instructions](methods.md#rebuild) include the source tables and both local decision records.
