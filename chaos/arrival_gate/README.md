# A 12-minute clock in barycentric time

**No stable phase appeared in MV Lyrae's light.** We tested one period of 720 s, allowing a shutter to dim either the first or the second half of a two-minute frame. Correcting TESS timestamps for light travel time lets the receiver test a clock at the Solar System barycenter. The same test on the spacecraft cadence grid checks whether a camera clock could fit as well.

Sector 53 selected a starting offset of 80 s after scanning 144 possible offsets. Its adjusted rank was 0.936. At that fixed position the next two sectors gave ranks of 0.525 and 0.196. We required ≤0.01 throughout. The later sectors preferred different clocks. Neither the [target](observed.csv) nor the simultaneous controls qualified.

## What the simulations resolve

We repeated [36 earlier 2% dimming tests](../resolved_gate/timing.md) that a receiver tied to the spacecraft grid had missed. All 36 passed the new timing test. The initial estimate picked the nearest 5 s grid point in 34. This comparison also changes the detector, coverage and phase requirements. We now test agreement at the initial position without requiring it to remain the maximum.

![Simulated attenuation and discrimination between arrival and camera clocks](arrival.png)

With continuous start times, **2% dimming gave 36/36 detections, 28/36 nearest phase estimates and 24/36 clear preferences for the correct clock**. Median absolute timing error was 1.86 s, with 90% at or below 3.04 s. The same detection rule also accepted all 36 signals injected on the camera clock. None of those passed the separate test favoring barycentric time.

At 1% dimming the receiver detected 30/36 simulated signals. No tested depth reliably identified the timing system across 30/36 trials. A deterministic 24-minute pattern also passed the preference test in 26/36 trials. The results set **no general limit on a transmitter**, and the method requires neither a chaotic source nor an independent message.

See the [protocol](protocol.md), [timing and replay checks](checks.md), [sensitivity](sensitivity.csv) and [decision](decision.json). Run `python verify.py` for offline checks. The TESS mission is funded by the NASA Science Mission Directorate. These observations came from MAST.
