# Two passages per star

Use the finer [geometry scan](counts.json). Sample each [path](targets.csv) at BJD − 2457000 = bjd + scale × u/1440. Use u = −150 to −20 minutes for ranking, +20 to +150 for testing, step 2. Each half stands alone.

- Linearly interpolate between good samples ≤2.5 minutes apart. Require ≥58/66 common points. Subtract the centred 11-point moving mean, then clip each residual series at ±4 times its mean absolute residual. Score by the lower Pearson correlation across SAP and PDCSAP, which share pixels.
- Freeze the 12 highest approach scores, breaking ties by TIC. Require both scores ≥0.45. Compare departure with 4,095 random two-minute shifts of the later window within its sector, excluding ±6 hours. Require ≥1,024 usable shifts and 12 × (1 + ties or better)/(1 + usable) ≤0.05.
- Repeat selection on displaced paths. Inject common fluctuations smoothed over 3 minutes in [256 stars](controls.csv). Check field neighbours and stellar periods for survivors.

Run `schedule.py`, `intersect.py 0.75`, `intersect.py 0.375`, `choose.py`, `retrieve.py`, `score.py`, then `score.py --late`. The two windows share a file. Ranking masks all samples from ten minutes before the centre onward.
