# Two stars, one arrival time, four light curves

[SETI Commons](https://seticommons.org/problems/cg-ztf-common-night-coincidences) proposed same-night changes in unrelated ZTF stars. [Cabrales et al.](https://arxiv.org/abs/2402.11037) tested timing relative to a supernova. Here the prediction is two positive, three-minute optical pulses timed to reach the Solar System barycentre together. A single ground telescope should see the two events **4–9 minutes apart** in our sample. Both stars must also brighten separately in TESS. This probes a deliberate choice of arrival time. Even 30 seconds requires relative path planning to about 0.06 au.

## Frozen opportunities

[Two-minute TESS targets](https://tess.mit.edu/public/target_lists/target_lists.html) in sectors 56–57, T = 12–14.5, [TIC](https://arxiv.org/abs/1905.10694) stellar distance below 100 pc. Require camera numbers differing by at least two. Use [ZTF image metadata](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html) for 30 s g or r exposures. Take UTC start JD 2459824.5–2459851.5 and 2459853.5–2459879.5, avoiding [safe mode](https://heasarc.gsfc.nasa.gov/docs/tess/sector57_summary.html). Sample exposures with CCD 8 quadrant 1 available, within 3.5° of the nominal field centre, then require a good quadrant containing the actual position by >20″. Apply INFOBITS < 33554432 to both steps.

Require ground time separation ≥240 s and corrected midpoint separation ≤30 s, first geocentric, then at Palomar. [OBSJD marks the start](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_pipelines_deliverables.pdf#page=96). Convert UTC +15 s to BJD TDB. Use individual [TESS barycentric times](https://doi.org/10.3847/1538-3881/ab93dd). The common centre is the mean of the two corrected midpoints.

`python geometry.py` builds [positions](positions.csv) and [pairs](pairs.csv) from metadata. The frozen sample has 499 stars, 1,424 star-exposures and 5,860 trials. These share only 137 exposure pairs on 27 nights, at most 75 pairs without exposure reuse. Availability of valid flux is still unknown.

## TESS discovery

1. Use finite positive SAP and PDCSAP with QUALITY = 0. Estimate the baseline by averaging the two side medians 6–30 min from the centre (≥8 points each). Fit fractional excess by least squares to the fraction of each 120 s bin covered by a 180 s box, requiring ≥171 s coverage. For the PDCSAP error use the larger of sector median quoted flux error and 1.4826 MAD of consecutive flux differences divided by √2, propagated through the fit.
2. Let p and s be PDCSAP and SAP excesses, z the PDCSAP significance. Let u be the PDCSAP excess when using the *other* star's terrestrial arrival time, shifting by its signed UTC separation. Score each pair by the minimum across both stars of z, 4p/0.03, 4s/0.015 and 4(p−u)/0.015. A score of four requires all four conditions on both stars.
3. Use only pairs measurable at all 41 common offsets −20 through +20 times 18 min. Randomly choose one offset per Palomar night, shared across every trial that night. Compare the observed maximum with 9,999 such maxima, including ties and adding one to numerator and denominator (seed 560057). This controls the full scan under approximate local time exchangeability. Also check spacecraft events and flares.
4. Freeze up to 12 pairs by descending score, breaking ties by pair ID, without reusing any star or ZTF exposure. Report the highest scoring pairs even if none passes. A candidate needs score ≥4 and a scan rank ≤0.05. No ground result rescues a failed discovery.

## Ground reserve and sensitivity

Only after publishing the nominations, check the exact [ZTF light-curve](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) visits. Use unflagged photometry of the correct source, band and quadrant. Compare to the median within ±365 days excluding ±1 day (≥20 other points). Subtract the median fractional change of up to eight nearest usable comparison stars within 3′ on the same exposure (≥3). Require both corrected excesses ≥3% and ≥4 times the larger of quoted and robust baseline scatter, including comparison uncertainty. Count uncovered tests. Inspect contamination, calibration and ordinary stellar variability before interpreting any survivor.

Inject common 5% and 10% boxes in measured TESS windows, jittering the centre uniformly within ±45 s. Report recovery of the numerical gate and sensitivity of the separate ZTF check at covered nominations. Report shared exposures and the limited duty cycle. Natural flares in these cool stars are an important background even with independent instruments.
