# Ground validation details

The [nominations](nominations.csv) fix the pairs and the [positions](positions.csv) fix the exposure, band, field, quadrant and sky coordinates. The two rows of each rank are a single prediction. All ranks are followed up for sensitivity, even if the TESS gate failed.

Use the [IRSA ZTF service](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) in the nominated band with at least 21 visits per object. Expand from 45″ to 90″ and then 180″ only as needed. Match the exact field and detector quadrant, require CATFLAGS = 0 and a midpoint within 1 s of OBSJD + 15 s. Use a single detection within 1.5″ of the TESS target-list position and reject a second within 3″.

For each object let x = 10^(−0.4 × [m − median baseline magnitude]) − 1. Use the same light-curve ID, with at least 20 unflagged baseline visits 1–365 days from the event. Use the larger of the propagated quoted error and 1.4826 MAD of baseline x. Add the baseline median uncertainty (1.2533 × baseline scatter / √N) in quadrature.

Subtract the median x of the nearest three to eight controls 6–180″ away, requiring both their individual quoted and baseline fractional errors ≤3%. Add their median uncertainty in quadrature, using 1.2533 / √N times the larger of their median error and 1.4826 MAD of their x. The [predeclared thresholds](protocol.md) apply to the corrected excess. The ground injection adds 0.05 or 0.10 to the target excess at unchanged noise. These are full-coverage pulses because ±45 s jitter, ±15 s timing mismatch and the 15 s half-exposure fit inside the 90 s half-width.
