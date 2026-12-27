# LHS 1817 retained a weak trace of its 2010 infrared variation

At 4.6 µm the binary was on average brighter near the old maximum than half an orbit later in **all four groups** of later visits. The smallest fitted contribution at that phase was **+0.422%** of mean flux, compared with at most +0.203% among 230 field stars. The sign survived a new correction for brightness errors shared by stars in the same scan.

**A continuous wave at a fixed phase is still unproven.** Four of the last six visits gave a negative projection. We selected this binary after seeing a much larger [2010 signal](../../phase/findings.md) and already knew the pooled later response. Activity on a synchronized star, changing illumination, magnetic emission and systematic errors remain plausible. The most useful new observation would cover full 7.44-hour orbits simultaneously near 4.6 and 12 µm, with repeated nights and unsaturated comparison stars.

![Individual visits, averages split by time and season, and the original field comparison](persistence.png)

## What we measured

WISE saw a roughly 5.7% wave twice in 2010, before the mean flux [fell by 4–5%](../../floor/findings.md). We set phase zero at the combined 2010 W2 maximum using the [joint spectroscopic clock](../../epoch/findings.md), period 0.3099280274 days. In each later visit we fitted a mean, one sine and cosine at that period, and a second pair at twice the frequency. The first cosine divided by the fitted mean is the **projection**. It is positive when the fitted curve is brighter at the old maximum than at its opposite phase. A positive value alone does not locate the new peak.

The [plan](plan.md) split 289 accepted NEOWISE scans in 21 visits during 2014–24 into early and late halves, then by alternating observing seasons as a proxy for scan direction. Visits within each group have equal weight. We ranked the weakest of the four group means. Requiring at least three visits per group left 230 of the original 250 controls.

| Visits | Count | Original projection | After scan correction |
|---|---:|---:|---:|
| 2–11, even | 5 | +0.436% | +0.462% |
| 2–11, odd | 5 | +0.422% | +0.506% |
| 12–22, even | 6 | +0.863% | +0.819% |
| 12–22, odd | 5 | +0.746% | +0.765% |

Only [14 controls](cells_2.csv) had all four signs positive. None reached the binary's minimum. The perpendicular sine and the reversed cosine [failed the same rule](scores.csv). Removing the second harmonic gave +0.404% at the weakest point, still above every control. The original projection was positive in 16 of 21 visits. The mean fundamental pointed 43° early in the first half and 21° late in the second. These noisy directions do not establish drift. Removing [one visit](omit.csv) at a time left a minimum of at least +0.246%. Removing any one scan left at least +0.298%.

## Could calibration or the clock explain it?

After seeing the field rank we [specified a second check](calibration_plan.md). For each scan we divided each reference star's flux by its own visit mean. The median of those ratios across 13–51 stars corrected the target and its uncertainties. We also used two disjoint groups of reference stars, keeping scans with at least ten references. All variants retained 21 visits.

| Reference stars | Scans | Weakest mean | Central 95% across clock draws |
|---|---:|---:|---:|
| No correction | 289 | +0.422% | +0.320 to +0.457% |
| All available | 289 | +0.462% | +0.339 to +0.536% |
| Even IDs | 285 | +0.430% | +0.308 to +0.494% |
| Odd IDs | 287 | +0.453% | +0.325 to +0.461% |

We varied period, epoch and the 2010 reference together. All 3,996 [usable draws](../../epoch/rv.csv.gz) out of 4,096 yielded positive minima in each case. The other 100 lacked enough scans in the earlier resampling. **These intervals cover the clock and reference phase only.** They exclude later photometric noise, blends, correlated residuals and period changes. The [full table](calibration.csv) includes uncorrected fits with the same missing scans. We kept the original field rank separate from these corrections.

## Sensitivity

The original rule required a positive minimum above at least 99% of controls. [Holding out each control](recovery.csv) gave 3/230 passes without a signal, 155/230 after adding a 0.5% fundamental and 229/230 at 1%. A 1% second harmonic alone changed the fitted fundamental by less than 10⁻¹² of the mean. These experiments hold errors and selection fixed.

Randomly [rotating the measured fundamental](rotations.csv) independently in each target visit gave 79/4,096 passes and none as high as the observed minimum. Adding a 1% wave then gave 3,970 passes. These are sensitivity checks under particular assumptions. The selected source, earlier [pooled result](../../phase/coherence.csv), shared observations and exploratory choices preclude a discovery probability.

## Replay

From this directory use the [project environment](../../requirements.txt). The following commands run offline from the [visit fits](coefficients.csv.gz), [scan factors](scales.csv), [target scans](../../floor/target.csv) and archived orbits.

~~~sh
python persist.py
python calibrate.py
python verify.py
python plot.py
~~~

To reconstruct the first two inputs run `python extract.py` first. It retrieves public WISE and NEOWISE photometry via NASA/IPAC IRSA using the [field queries](../../floor/retrieve.py) and checks query IDs, counts, comparison selection and coverage. The offline verification independently refits the target, checks [individual visits](by_visit.csv) and uses QR decompositions for the clock draws.

[Five follow-ups](../README.md) · [LHS 1817 overview](../../LHS1817.md)
