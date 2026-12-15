# CSI 2264 | Can the infrared brighten when a star dims?

## Before opening the photometry

This is a two-stage search for a particular *sign* and timing of variability. An optical dip must accompany an **absolute increase** of the unresolved source at both 3.6 and 4.5 microns, relative to nearby epochs. A smaller infrared dip than expected for a black screen is common for dust and does not qualify. Only a recurring event will be followed up. No model fits to the unseen fluxes were used to set these cuts.

The [CSI 2264 archive](https://irsa.ipac.caltech.edu/data/SPITZER/CSI2264/index.html) contains simultaneous CoRoT and warm Spitzer observations of young stars with active disks. [Cody et al. (2014)](https://arxiv.org/abs/1401.6582) already studied correlations and morphologies, and [Stauffer et al. (2015)](https://arxiv.org/abs/1501.06609) studied short dips including optical and infrared behavior. Those published results informed this choice. Their classifications use the whole campaign. The second half below is a computational holdout within this project, not an independent experiment or a claim of first inspection.

## What a heated occulter could do

Take an illustrative 4000 K star with radius 2 solar radii and mass 0.8 solar masses. Ignore limb darkening. A perpendicular black sheet just large enough to hide fraction δ of the projected stellar disc intercepts a fraction δ(R/2r)² of the total luminosity at orbital distance r. This is much smaller than the apparent loss along our line of sight. At inferior conjunction the observer sees the back of the sheet. For perfect heat transport and N emitting faces of equal area the equilibrium temperature is

    T = T_star sqrt(R/r) N^(-1/4).

N = 2 gives the isothermal slab. N = 1 gives an optimistic limit with all captured heat reradiated toward the outward hemisphere. The inward side alone could be hot in a poorly conducting screen. For an opaque screen at the same projected area the most favorable *new* flux change in a narrow band is

    q = δ [Bν(T)/Bν(T_star) − 1] / (1 + Dν),

where Dν is steady extra flux divided by stellar flux. The expression assumes the full thermal term appeared during the dip. A body in a circular orbit is already illuminated before transit, making that assumption unusually generous. A passive screen of this kind remains a **negative** excursion. The area ratio needed to reach +2% at a given T and no dilution is (1 + 0.02/δ) Bν(T_star)/Bν(T). It describes a larger emitting surface at the same temperature. It requires a different energy budget or geometry.

For a 10% dip and a five-day orbit (0.053 au), only 0.077% of the bolometric luminosity is captured. Two-face emission at 1407 K contributes at most +1.07% and +1.41% of stellar flux before subtracting the blocked starlight. Net changes are −8.93% and −8.59%. A change of +2% would require about 11.3 and 8.5 times the obscured area emitting at that temperature. The two bands are monochromatic illustrations. Neither the stellar parameters nor the period are assumed for any particular object. See [geometry.csv](geometry.csv) and [geometry.py](geometry.py) for 3, 5 and 8 days and both redistribution limits.

For reprocessing of a luminosity change, the extra path delay is r(1 − cos θ)/c, where θ is measured from the observer's direction as seen from the star. It is zero at central conjunction and 0.3–0.6 seconds at the projected stellar limb for these examples. Even the far side at the same radius gives only 38–73 seconds. Thermal relaxation near equilibrium is approximately C_A / (4 N σ T³) for areal heat capacity C_A. For two faces and C_A from 10³ to 10⁶ J m⁻² K⁻¹ the example spans 0.5 seconds to 21 minutes. Thicker material can respond much later. Light travel and short thermal lags are unresolved. We test overlap on a timescale of hours, with no delay scan.

## Systems and times

[schedule.py](schedule.py) requests only IDs, classifications, positions, flags and heliocentric modified Julian dates from the [IRSA TAP service](https://irsa.ipac.caltech.edu/TAP). No flux, magnitude, uncertainty, infrared morphology, or variability statistic is requested. Its source tables are csi2264t1 for the published CoRoT class, [csi2264t2](https://irsa.ipac.caltech.edu/data/SPITZER/CSI2264/gator_docs/csi2264t2_colDescriptions.html) for the optical clock and [csi2264t3](https://irsa.ipac.caltech.edu/data/SPITZER/CSI2264/gator_docs/csi2264t3_colDescriptions.html) for infrared times. The archive's [delivery notes](https://irsa.ipac.caltech.edu/data/SPITZER/CSI2264/docs/CSI_deliverydoc_v9.pdf#page=6) define IRAC flag 1 as good.

* Take every D or QPD optical dipper, plus N (nonvariable), P (periodic) and QPS (quasi-periodic symmetric) comparison stars. Use the archive's published 2011–2012 morphology. No infrared class cut. Retain the binary flag.
* Separate intervals [55898.8, 55913.4) and [55913.4, 55928.0) HMJD before any pairing, baseline estimation or measurement query. The latter is the reserve. No data cross the boundary.
* Use good IRAC times in each band. Require the nearest CoRoT sample to be within 10 minutes of **each** band. Pair 3.6 and 4.5 within 30 minutes, closest separation first, no reuse. Ties use earlier 3.6 then earlier 4.5. Refer to a pair by its midpoint.
* An anchor is a pair with at least two other pairs on each side at separations of 0.36–0.68 day, inclusive. For each half require at least 60 pairs, 40 anchors and five possible nonoverlapping anchor windows (centers more than 1.36 days apart). The last count is a sampling ceiling before dip or field checks.
* [selection.csv](selection.csv) and [coverage.csv](coverage.csv) record all 97 systems and both halves. [times.csv.gz](times.csv.gz) records pair midpoints, actual infrared times, nearest optical times, anchor status and the number of eligible N stars with an anchor within 45 minutes, excluding self.

| Eligible group | Stars | Early pairs | Reserve pairs | Early anchors | Reserve anchors | Early / reserve maximum disjoint |
|---|---:|---:|---:|---:|---:|---:|
| D and QPD | 22 of 35 | 2604 | 3238 | 1642 | 2511 | 129 / 192 |
| N, P and QPS | 37 of 62 | 4285 | 5322 | 2527 | 3932 | 219 / 318 |

The 22 comprise 10 D and 12 QPD. The 37 comprise 16 N, 4 P and 17 QPS. For the 22, the median pair separation between bands is 18.6 minutes and successive midpoints are typically 1.69 hours apart, with substantial gaps. Requiring at least five comparison anchors leaves 1553 and 2419 dipper trial times. These counts do not measure dip yield.

## Locked measurement and nomination rule

1. Query only the early half first. Convert magnitudes to relative flux via 10^(−0.4 m) with any constant scale per star, band and half. Drop nonfinite measurements and documented missing values. Use medians for duplicate times. Work on the archived pairs. If a necessary value is missing, discard the pair in both bands and enforce the original anchor coverage again. No manual excisions or shifts. Use days and inclusive bounds with timestamps rounded to 10⁻⁸ day.
2. At every anchor compute one raw contrast q_b per IRAC band. Use the median of pairs with midpoint within 0.075 day of the anchor divided by the arithmetic mean of the two shoulder medians at offsets [−0.68, −0.36] and [+0.36, +0.68] day, then subtract 1. Require two pairs on each shoulder. For each eligible N star take the nearest such raw anchor within 45 minutes, earlier in a tie, excluding self. Require at least five distinct reference stars. Let c_b be their median raw contrast. Define calibrated q'_b = (1 + q_b)/(1 + c_b) − 1. Score each valid anchor by u = min(q_36, q_45, q'_36, q'_45). A field correction alone can never create a positive result.
3. Select events using only optical flux and timing coverage. At valid anchors take median optical flux within ±0.035 day (at least three samples), each outer shoulder as in step 2 (at least 12 optical samples each) and two inner shoulders at offsets of 0.12–0.28 day on each side (at least six samples each). Require the central flux to be at least 5% below the mean of the two outer medians, 3% below **each** outer median and 1.5% below **each** inner median. This targets compact dips and loses broad troughs. Rank by optical depth relative to the outer mean, deepest first, earlier in a tie. Accept an event only if every previously accepted center in this star and half lies more than 1.36 days away. No infrared amplitude criterion enters the event list.
4. For a star with at least two such events, let S be the median u over all events. The recurrence gate requires S ≥ 0.02 and at least two events with u ≥ 0.02. Among eligible **dippers** passing this early gate nominate only the highest S, ties by lower Mon number. Write the early ranking and nomination (including a null nomination) for public locking before retrieving the reserve. No promotion of a runner-up. The search over 22 early targets makes its highest score exploratory.
5. The same star must pass the same recurrence gate in the reserve and attain a one-sided empirical rank ≤ 0.05. Within that star and half order all field-qualified infrared anchors by time. Shift the event indices together by each possible integer offset modulo the list length, preserving the paired channels and their field controls. Keep shifts with all event centers more than 1.36 days apart in real time. For each retained shift recompute S. Rank is the fraction with S at least the actual value, including the identity. Require at least 20 retained shifts. Gaps distort durations under this rotation, and neither intrinsic disk variability nor sample selection is exchangeable by construction. Treat the rank as a background comparison, never a calibrated discovery probability.
6. If no star qualifies in the early half, the primary test ends without a nomination. Still process the reserve for fixed sensitivity and descriptive comparisons. No reserve-only, pooled, or alternative-window candidate can pass this test. Report outcomes for all eligible systems, including P and QPS controls, event signs, sample counts, field residuals and single-event sensitivity. Show how dropping each event changes S for any nominee. Do not select alternative delays, optical thresholds, or infrared colors after inspection.

## Sensitivity and interpretation

With independent 1% single-point errors, one central pair and two samples on each shoulder give about 1.12% noise per band for a mean-based contrast. Medians, field subtraction, variability and correlated photometric errors modify this estimate. Measure recovery by injecting additive pulses into the *observed* two-band fluxes at all accepted optical events, using 1%, 3%, 5% and 10% of each band's original local shoulder baseline. Use a Gaussian with FWHM 0.20 day centered at the optical anchor, evaluated at the actual individual infrared timestamps. Repeat steps 2, 4 and 5 for each amplitude with event positions fixed. Report conditional per-star gate and rank recovery by half and combined, distinguishing a lack of repeatable optical events from insufficient infrared precision. This is sensitivity to an extra component on top of genuine variability, including any genuine infrared dimming. It does not measure completeness for all possible obscurers.

Even a repeat would test a compact, time-variable, grey-screen explanation only under stringent assumptions. A warped inner disk can cover the line of sight while a larger hot surface rotates into view. Accretion can heat a disk while a funnel hides a hot spot. Wavelength-dependent opacity, scattering, binaries, blends, correlated trends or detector position can also reverse the sign. Nonvariables constrain field-wide structure, not source-specific systematics. Neither a temporal coincidence nor a two-band color establishes an energy source, much less technology.

## Reproduce the pre-photometry stage

From this directory with Python, NumPy, pandas, requests and SciPy installed, run

~~~sh
python schedule.py
python geometry.py
~~~

The schedule uses a local scratch cache, a single request at a time and delayed retries. The same files can be regenerated without querying any photometry. Data credit goes to the CSI 2264 team, CoRoT led by CNES, the Spitzer Space Telescope and the NASA/IPAC Infrared Science Archive at Caltech.
