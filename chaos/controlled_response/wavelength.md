# Supplementary control with pulses at a different wavelength

The primary [two-level test](protocol.md) has been scored. It lacks same-clock omissions. Can an equal or larger pulse in the input monitor produce fewer output triggers when the light is detuned? A positive answer would weigh against simple amplitude leakage and leave the laser and filtering responses as ordinary explanations.

In the same [Puts et al. archive](sources.md), Fig. 10 contains a third acquisition on August 13. The supplied plotting script loops over runs 0–9. The files include runs through 15 with a 16-entry peak-wavelength vector. The paper already reports changing excitation with wavelength. The supplemental check specifically requires a **larger monitored input peak** and fewer output crossings, including the longer-wavelength endpoint outside the script loop.

We inspected the 49.0 mA development runs 0, 5, 9 and 15 and the source script before choosing this comparison. At this current, run 9 was near 1547.07 nm and run 15 near 1549.34 nm. Run 0 near 1543.58 nm had lower input readings. Freeze before processing these traces at the other five gain currents. Use runs 0, 9 and 15. Keep the 1.2 V reverse bias and record the actual wavelength vector. Compare 9 with 15. Run 0 is included for context.

Measure each of 200 clock periods per trace separately. Subtract the median, then take the maximum on a 25 ps interpolated grid from 1.0 to 2.4 ns for the input monitor and from 6.8 to 8.2 ns for the output. The broad window permits wavelength-dependent delays. A second output window 3 ns earlier estimates empty-time crossings. Retain the 35 mV threshold. Per current require all of the following.

* Run 15 has a median input peak at least 5% larger than run 9 and its measured wavelength is at least 1.5 nm longer.
* Run 9 has at least 10 percentage points more output triggers.
* At most 5% of empty windows trigger in either run.

Report how many held-out currents meet all conditions, without changing the main scores. Detuning affects optical coupling and may affect the measurement path. Monitor voltage does not fix absorbed energy. Pulses were present at all three wavelengths, so even this comparison is not a randomized omission experiment. The compact peak reductions carry the [source license](sources.md).

