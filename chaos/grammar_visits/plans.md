# Target selection for a three-visit optical test

The [Allen Telescope Array search of TRAPPIST-1](https://arxiv.org/abs/2409.08313) used radio observations during predicted planet–planet occultations. The [TESS ellipsoid search](https://arxiv.org/abs/2402.11037) tested photometric anomalies near expected arrival dates. The [previous optical search](../joint_optical/protocol.md) looked for a shared clock, nonlinear update and parity rule. Here the prediction concerns restrictions on transitions that can be learned without a known symbol alphabet. A new sample of nearby planet hosts supplies three widely separated observations per star, with the last one held back. Planet properties set priorities. None establish habitability, traffic, beam alignment or a probability of detection.

## Metadata only

Use the [NASA Exoplanet Archive composite table](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) within 100 pc and require a TIC identifier. Drop entries with a controversy flag or unknown flag. Group by TIC and require at least one of the following.

* **multiple** means at least two distinct remaining planet names.
* **small** means a transiting planet with listed radius 0.5–1.6 Earth radii.
* **moderate** means listed stellar irradiation 0.25–2 times Earth's and listed radius at most 2.5 Earth radii. Composite-table radii can be estimates, particularly for nontransiting planets. This is a selection proxy. It provides no surface temperature measurement.

Exclude every TIC in the [earlier 775-target analysis](../joint_optical/forecast.csv). Match by TIC to the [two-minute TESS target lists](https://tess.mit.edu/public/target_lists/target_lists.html) through sector 96. Use target-list T magnitude at most 14 and the existing [observing schedule](../../sync/spans.csv) with at least 18 scheduled days and a 20–33 day span. Choose the earliest and latest eligible sectors as A and C. Select B to maximize the smaller gap between successive scheduled midpoints, breaking equal gaps toward the earlier sector. Require both gaps to be at least 180 days.

The [selection](selection.csv) fixes all three visits before this analysis retrieves any photometry. Use two-minute SPOC light curves, matching TIC, sector, camera and CCD. Keep missing products as failures of coverage. No replacements. Acquire A and B first. Record the A/B forecast checkpoint and input hashes before requesting any C file. No flux or crowding threshold enters target selection.
