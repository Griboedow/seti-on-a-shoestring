# Does an offset radio source become visible in circular polarization?

**The radio position lay farther from its star on 38 of 70 more strongly polarized visits** (one-sided p = 0.275). After scaling by position errors, 34 of 70 went farther (p = 0.640). The [prediction](radius-plan.md) required both p ≤ 0.01 and agreement across sky halves. Neither test passed.

An unresolved circularly polarized source offset by d from an unpolarized star can move the combined radio position by d |V|/I. Each [comparison](pairs.csv) uses the same star, two different dates, the same frequency, similar brightness and similar position errors. In a pair with two polarization detections, both needed the same handedness. A V upper limit supplied a screening interval. The 140 visits used different ASKAP scheduling blocks. The sample excludes the 148 stars used in the [rotation test](../thirds/plan.md).

## A coordinate check changed the experiment

We first planned to measure **direction**. In the archived `radio.dat` all 5,567 selected radio positions on 1,437 stars have right ascension and declination on a 0.1° grid. The median quoted coordinate errors are 0.8 arcsec. The radio coordinates within each of the 38 [selected quartets](quantized.csv) are identical, despite some long strings of decimals. For example, SRSC 00015 has right ascension 193.099999999999994° on all four dates.

Correcting those fixed numbers for stellar motion produced an apparent time trend in 37 of 38 quartets. The [directional test](plan.md) and any sensitivity estimate based on those vectors are unusable. We then fixed a different prediction using only the archived `Match_separation` in arcsec. That field preserves much finer numbers for the distance from the proper-motion-corrected optical position. We excluded the two stars whose distances we saw during diagnosis. Independent image astrometry would be needed to verify the catalogue distances themselves.

## Controls and reach

* In each half by right ascension, 19/35 visits were farther in the more polarized state. When the quoted position error was larger in that state, 17/24 pairs went farther. When it was smaller, 5/15 did. Scaling reduced those counts to 12/24 and 6/15. The [split counts](results.csv) show why noise matters.
* Adding a simulated 2″ separation at every star passed 925/2,048 times. Randomly swapping fractions in half the pairs passed 2/2,048. At 1″, only 5/2,048 passed. At 4″, 13 sources no longer met the unresolved approximation. Dropping the resolution and matching constraints would raise recovery there from 263 to 2,048.
* The smaller beam axes span 5.5″–16.1″, median 12″. Inverse parallaxes give approximate distances of 1.3–294 pc, median 56 pc. A projected separation of 50 AU passed just 1/2,048 [injections](recovery.csv). These are checks on selected radial errors with unknown directions randomized. Ordinary stellar companions, blends and errors in Stokes V can mimic the effect. The data provide little sensitivity at planetary distances.

## Reproduce

From this directory run `python quality.py && python radius.py`. The [input subset](visits.csv.gz) comes from the [Sydney Radio Star Catalogue v2.0](https://doi.org/10.5281/zenodo.23875628), [Driessen et al.](https://arxiv.org/abs/2612.12280), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). It keeps the astrometry, beam and polarization fields used here. Run `python reduce.py` first to rebuild it from the two fixed-width tables. A replay reproduced all output tables byte for byte. `python verify.py` reads the original rows directly, checks the coordinate ties and independently sums both binomial tails.
