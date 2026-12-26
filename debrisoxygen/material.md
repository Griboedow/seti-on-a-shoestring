# Can different episodes of delivery hide a refractory excess?

**PG 1225−079 exceeded both calcium and titanium bounds in the two-star follow-up. The result weakens under plausible extra errors.** This is a measurement of how far its ratios lie outside a particular reference family. Natural mineral separation and geological processing are sufficient reasons to investigate such differences. [Xu et al.](https://arxiv.org/abs/1302.4799) already found evidence for processed material at both follow-up stars. We make no inference of life or technology.

## A test with a blind spot

For any mixture of any of 958 reference compositions, each delivered at any time within the last Mg settling time, we bounded the possible pairs of ratios using a [convex polygon](minerals.md). An atmosphere enriched in refractory solids might have high Ca/Mg given Si/Mg, then independently high Ti/Fe given Cr/Fe. The first 17 systems are the oxygen sample. Only 13 allow the second measurement.

No primary passed the 95% rule. [WD 1551+175](mineral_forecast.csv) led with **88.4%** of draws above the calcium boundary. Only **39.8%** were above the titanium boundary. On that plane the method abstained in 47.0% of draws because Cr/Fe itself fell outside the modeled range. Refining 64 to 256 time intervals changed the largest directional fraction on each star by at most 0.19 percentage points. [Calcium](calcium.csv) · [Titanium](titanium.csv)

The test missed **all 1,664 tenfold enhancements** in the [simulations](mixtures.csv). Ninety-one passed calcium at GD 424. Eighty-two passed titanium at HS 2253+8023. There was no star on which both passed. The failure persisted for tenfold depletions. This negative result offers little information about actual material.

## Two disjoint abundance contrasts

For a [revised test](contrast.md), compare Ca with the geometric mean of Mg and Si, then Ti with that of Cr and Fe. A point outside the horizontal range still has both contrasts. We bounded each over the whole polygon, including stationary points on its edges. The screening threshold requires **both** contrasts beyond their respective bounds in the same direction by 1.645 reported errors. No original star passed both. Among 6,656 new mixtures per level we recovered 6,050 tenfold enrichments but just **one** at +0.3 dex. Zero unmodified controls passed. This is a limited model of uniform enrichment and independent errors. [Original sample](original_contrast.csv) · [Recovery](original_rates.csv)

### Two more systems

Of the two other qualifying systems in the compilation, **GD 362** exceeded the calcium bound by 2.49 errors but had ordinary titanium. Its atmosphere label carries a caveat in the source. **PG 1225−079** exceeded both bounds. Its Ca contrast was −0.585 dex against an upper bound of −0.875. Its Ti contrast was −1.105 against −1.230. The margins were **2.51 and 2.49** errors. The test recovered 972/1,024 tenfold enrichments on simulations of these two systems, just 1/1,024 at +0.3 dex and 0/1,024 unmodified controls. [Transfer](transfer_contrast.csv) · [Recovery](transfer_rates.csv)

![How delivery time and abundance precision affect the two margins at PG 1225−079](stress.png)

## Checking the published measurements

All six abundances and errors agree with [Xu et al. Table 5](https://arxiv.org/pdf/1302.4799#page=9). Although the compilation labels the row Klein 2011, Mg and Si in this table include newer ultraviolet results. The four other values come from [Klein et al.](https://arxiv.org/abs/1108.1565). We repeated the calculation under the older sinking times printed alongside these measurements, which differ substantially from the compilation. Dashed lines use that older table. Solid lines use times reproduced by interpolating the grid with overshoot. Each model uses its own Mg time.

* Sinking with and without overshoot gives titanium margins of 2.49 and 2.42 at one Mg time. The first failed steps are **1.80 and 1.70** Mg times respectively on a 0.05-step grid. The older table gives a margin of 3.58 at one Mg time and keeps both above threshold through ten Mg times. The orange curve therefore depends on the sinking model.
* Adding just **0.047 dex** of independent error per element in quadrature is enough to remove the titanium pass with overshoot. An error floor of 0.1 dex gives 1.94 and 1.02 errors. Even the older table fails the joint requirement under that floor. A synthetic alternative error assignment from row 380 gives 1.31 and 0.44 for the overshoot model. That row is a stress case, not a second measurement. [Protocol](PG1225.md) · [Sensitivity](stress.csv)

Neither the elemental errors nor the 958 abundance templates represent all possible geologies, covariance or systematics. The fresh sample consists of just two literature objects, selected for complete chemistry. The two contrasts share a star and a sinking model. Their disjoint elements do not justify multiplying two significance levels.

An [independent audit](audit.md) preserved all 90 contrast decisions with exact bounds. Substituting ultraviolet Fe reduced the Ti margin at PG 1225−079 to 1.16 errors.

## Reproduce

Run `python minerals.py`, then `python minerals.py --transfer`, `python mix.py`, `python contrast.py`, `python contrast.py --transfer`, `python stress.py`, `python material_checks.py` and `python plot.py` here. Inputs come from the [pinned compilation](findings.md#files-and-reproduction) and its stellar compositions file, whose digest is in [minerals.py](minerals.py). The verifier checks supporting lines against every uncompressed reference, the contrast extrema by numerical scans, and the published decisions.
