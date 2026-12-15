# How to measure a step

Use [QLP timing corrections](https://tess.mit.edu/qlp/) v02 for sectors 74–79. [Difference photometry](https://arxiv.org/abs/2011.06459) can dilute amplitudes. Keep the same SAP scale on both sides of the sector midpoint. The selected FITS files contain both halves. Before validation we use only timestamps from the second half to define the split.

[Fit](eclipse.py) the early minima, period and contact width with overlapping disks at the ASAS-SN inclination. Fit a separate intercept and slope per eclipse and allow smooth curvature. The two measured centres need not be half a period apart. Use d² = cos² i + sin² i sin²(2πΔt/P) around each centre.

[Measure](edges.py) the step on the original flux in ±6 exposures. Fit a cubic plus a one-exposure ramp per edge and orbit. Use the larger of measured orbit scatter and propagated noise from second differences. Try outer half-durations 100 seconds apart in both orientations. Average the two edges with equal weights.

In [simulations](test_midpoint.py), a 0.4% step biased the predicted inner contact by 1.7 exposures. For early pairs passing the gate, add back both implied losses twice, refitting geometry each time. Use fresh copies of the early flux, the same outer duration and no inner step measurement. Freeze all later times.

Run [`catalogue.py`](catalogue.py) for the ASAS-SN table and [38 QLP lists](sector_lists.csv), then `sample.py`, then `retrieve.py`, `run.py` and only after freezing the predictions, `run.py --late`. Use `python -m unittest test_midpoint` for the analytic checks.
