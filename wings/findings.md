# Does LHS 1817 hide a large 3.4 μm oscillation in saturated WISE pixels?

**Removing the cores did not reveal the predicted W1 signal. The experiment also failed a required positive control.** The 2-pixel mask recovered just 2.82 ± 1.68 mJy of the expected 7.40 mJy March signal at 4.6 μm (W2). That miss is 2.72 times the working error, beyond the [prespecified tolerance](protocol.md) of two. The W1 estimates favor a weaker signal than a simple power law predicts, but these data do not establish a spectral break. There is no evidence for technology here.

The [previous analysis](../magnetic/findings.md) found simultaneous March 2010 oscillations of 7.41 and 3.80 mJy in W2 and W3. Extending one variable spectrum proportional to frequency raised to +0.737, with a common peak phase, predicts **9.36 mJy at 3.4 μm (W1)**. The March W1 catalog semiamplitude was 1.78 ± 1.36 mJy. In September, keeping that spectral slope and using the second W2 peak predicts 9.50 mJy. This is a persistence check because September W3 is noisy.

## The fixed test

I measured 56 full-detector images, 14 per band in each visit. All 56 target fits passed the pixel and calibration requirements. W1 had at least one [saturated core pixel](wings.csv) in 4 of 14 March images and all 14 September images. No saturation bits appeared in the target’s retained annuli. The wings contained a median 19% of modeled W1 light in each season. The signed amplitudes below measure the component peaking with W2. A negative estimate near zero does not establish an opposite-phase signal.

| Visit and band | Scans | Expected mJy | Wing fit mJy | Equal-weight catalog mJy | Held-out stars / within 0.5 mag | Median injected response |
|---|---:|---:|---:|---:|---:|---:|
| March W1 | 13 | 9.36 | −0.43 ± 3.44 | +2.03 | 7 / 4 | 0.990 |
| March W2 | 13 | 7.40 | +2.82 ± 1.68 | +7.71 | 8 / 3 | 0.995 |
| September W1 | 14 | 9.50 | −6.26 ± 6.34 | −2.02 | 9 / 6 | 1.003 |
| September W2 | 14 | 7.52 | +5.79 ± 2.35 | +7.47 | 10 / 4 | 1.004 |

[The catalog column](catalog_match.csv) applies the new estimator to the older catalog data on exactly these scans. Changing the weighting cannot explain the March W2 discrepancy. The formal one-sided 95% W1 sensitivities are 8.71 mJy in March and 5.29 mJy in September. **Do not use these as calibrated exclusions.** The failed W2 check, radius dependence and shared errors among field stars make them optimistic. September’s low upper bound partly reflects its noisy negative coefficient.

A saturated comparison shows why the distinction matters. In September, [J060532.58+604026.4](harmonics.csv), W1 = 7.515, had a signed coefficient of −5.64%. Adding the full +4.75% model to its measured pixels restored the injected increment almost exactly, yet the total remained **−0.89%**. The baseline variation could include stellar as well as instrumental effects. Two March and three September W1 comparisons had saturated cores in at least one frame.

![Fixed-phase predictions, WISE wing measurements and injected controls](comparison.png)

## An 11-second control

In [two images of the same March scan](repeat.csv), LHS 1817 moved from row 86 to row 1001. Its W1 wing estimate dropped from 200.61 to 174.89 mJy, a **13.7% drop** relative to the pair mean. Neither image had a saturated core. The specified smooth oscillation would change by less than 0.004% in 11 seconds. Nine of ten other matched stars also fell in W1, including a 19.6% drop for the sole held-out bright star. W2 changed by +2.8% on the target. The pair exposes a large error in this wing measurement, without identifying a unique instrumental cause.

![Two real W1 images and the changes in neighboring stars](repeat.png)

A [local prediction](edge_plan.md) made after seeing March and before inspecting September photometry **failed**. March W1 calibrators at rows ≥984 were 1.76 percentage points lower than at rows 32–95 relative to the frame gain. In September they were **8.10 points higher**. The [row comparison](edge.csv) and [full row profile](detector_rows.csv) rule out simply carrying the March decrement over to the opposite scan direction. They do not prove a stable bias of either sign. No row correction was applied to the primary result.

## What survives the checks

* **Mask size matters.** With the planned 1.5-pixel exclusion, March and September W2 give 8.50 ± 1.76 and 7.08 ± 1.93 mJy. W1 gives 1.58 ± 3.48 and 2.77 ± 5.50 mJy, with working upper bounds of 9.98 and 13.24 mJy. At 2.5 pixels March W2 falls to −0.66 ± 4.21 mJy. Every [mask and calibration variant](sensitivity.csv) gives a W1 point estimate below the nominal forecast. The sign of W1 itself changes.
* **A calibration-only follow-up makes the scale clearer.** After seeing the March discrepancy, I [combined the three radii](combined.csv) with nonnegative weights summing to one, minimizing robust fractional residuals on the 9–11.5 mag calibrators. Five folds split by stellar identity checked predictive scatter. The frame gains remain shared. Calibrators placed 82–85% of W1 weight and over 99% of W2 weight on the smallest mask. The resulting March and September W2 coefficients are **8.50 ± 1.76 and 7.07 ± 1.91 mJy**. W1 gives **1.28 ± 3.14 and 1.19 ± 4.97 mJy**. The corresponding W1 sensitivities are about 9 and 11 mJy. This exploratory reduction illustrates the practical precision and cannot replace the original test.
* **The comparison stars share errors.** Every March W2 control had a negative coefficient. Subtracting each control from the target on their [exact common scans](matched_scans.csv) gives a [median difference](matched_summary.csv) of +5.45 mJy in March and +6.22 mJy in September. The corresponding W1 differences are +0.62 and −7.04 mJy. The pairs share the same target. Treating them as independent measurements would overstate the precision. An exploratory [focal-plane and subpixel correction](field_check.csv) trained on calibrators reduced the March W1 scatter modestly and did little for W2. A [paired color check](color.csv) also retains common detector uncertainty.
* **Injected light survives.** The planned injection left all 7 March and all 9 September W1 control coefficients above the measured target coefficient. In a separate [additive test](additive.csv) the recovered W1 increments on LHS 1817 were 1.008 and 0.965 times input. Control responses ranged from 0.978 to 1.027 and 0.913 to 1.011. These checks show that processing can transmit a signal in measured pixels. They cannot compensate for a coincidental opposing error in the original frames.
* **Simple blending has little effect here.** Omitting the flagged 9.57-arcsec neighbor moves March W1 by 0.08 mJy and September by 0.64 mJy. Also fitting the wings of the [brighter star 27 arcsec away](wide_neighbors.csv) moves the original W1 coefficients by just 0.07 and 0.15 mJy. Unresolved contamination remains possible.
* **The forecast has its own uncertainty.** A [paired scan bootstrap](forecast.csv) resampled the 12 March W2/W3 scans 30,000 times, preserving their common W1 measurements. The central 95% range of the W1 prediction is 4.76–15.04 mJy. Projecting W1 onto each resampled W2 peak gives a forecast-minus-wing range of +3.15 to +16.88 mJy. This describes the observed sample under exchangeable scan resampling. It omits unmodeled position-dependent errors, protocol selection and any true phase lag between bands. It cannot repair the failed control.

## What is new here

The orbital period, target selection and catalog anomaly were already known. The [frozen plan](protocol.md) and [input tables](frames.csv) were [published before this image test](https://github.com/Griboedow/seti-on-a-shoestring/commit/1759796). WISE already [fits the wings of saturated stars](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec2_2.html) in its catalog pipeline. What changes here is a uniform, deliberately larger core exclusion on **every** exposure, including unsaturated ones, for both bands and all comparison stars, with independent frame calibration and an explicit signal recovery check. This tests reduction sensitivity using the same photons.

In the 2010 cryogenic survey the approximate half-saturation thresholds were W1 = 8.1 and W2 = 6.7 mag, with appreciable dependence on background and where the star landed within a pixel. LHS 1817 has AllWISE W1 = 7.967 and W2 = 7.777. W1 therefore needs a direct saturation check, and W2 provides a control with a known orbital variation. The [three-band calibration notes](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec7_3b.html) describe detector warming and the changes to the flats between visits.

## Method and audit trail

* [The input exposures](frames.csv) use the [previously computed phases](../phase/orbit.py) on the [Winters et al. orbit](https://arxiv.org/pdf/2004.11225#page=15). Average duplicate exposures in scan 02773a and fit distinct scans with equal weight. The 0.015-cycle ephemeris uncertainty is largely common to simultaneous W1 and W2. Define φ₀ = 0.933676 for March and 0.959413 for September. Fit intercept μ plus C cos[2π(φ−φ₀)] and S sin[2π(φ−φ₀)]. The primary quantity is C/μ, with sign retained. Multiplication by the [catalog season mean](../magnetic/band_fits.csv) converts to nominal mJy. A negative value represents an opposing component at the W2 peak. The free semiamplitude √(C²+S²)/μ is positive even for noise.
* [The IRSA files and SHA-256 digests](downloads.csv) identify full single-exposure detectors, [mask images](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4a.html) and the official [single-exposure templates](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4c.html). Reject nonfinite pixels and bits 0–18. Count saturation flags from bits 10–18. Use the FITS world coordinate solution at the catalog positions, with Gaia proper motion and geocentric parallax for the target. Exclude pixel centers inside 2 native pixels (about 5.5 arcsec) of this starting position and beyond 7.5 pixels. The masks never follow the fitted shifts.
* Interpolate the 9 × 9 calibration grid bilinearly across the detector and with cubic splines on the one-eighth pixel PSF grid. Fit only retained pixels, using ordinary least squares for a profile, sky plane and catalog neighbors inside 9 pixels. Iterate two centroid coordinates by up to 0.5 pixel per axis. The nearby source at 9.57 arcsec has artifact warnings in both bands. Its fitted scale is free, even if negative. [Frame-level results](target_frames.csv) include shifts, masked counts, retained template weight and neighbor estimates.
* [Field stars](stars.csv) with 9 ≤ mag < 11.5 set a separate [median counts per mJy](calibration.csv) for each frame and mask radius. The target and the [held-out stars](photometry.csv) of 7 ≤ mag < 9 never set these gains. The primary gains used 80–115 calibration stars per image. The [scan fits](harmonics.csv) flag each failed coverage cut. A [single outer-mask fit](losses.csv) on a comparison star failed near the frame boundary. A star can be a calibrator in one band and a comparison in the other. For the [sensitivity summary](sensitivity.csv), take the larger of the delete-one-scan jackknife error and the robust scatter of control coefficients, also including the magnitude-matched scatter where at least five stars qualify. Add the absolute median control offset and a one-sided Student margin with n−3 degrees of freedom to the signed estimate, then divide by the median injection response. The working upper limits are model-dependent. Stars share frames and some stellar variability is inevitable.
* For the primary injection, add the predicted fractional sinusoid times the actual retained pixels after subtracting the fitted sky and neighbors, and rerun the profile fit. This checks transmission and timing with real noise. A nearly unit response is expected because the model scale is linear. The more demanding [additive injection](additive.csv) uses the **header** zero point, static source flux, original sky position and nearest grid-cell template to set a perturbation without a fitted stellar profile. Recover it with the original interpolated fit and empirical gain. This second check is exploratory. Both operate after photon detection and leave all mask bits fixed. Neither can prove linear response of the detector itself.

## Reproduction

Use Python with NumPy, pandas, SciPy, Astropy, requests and Matplotlib. The repository includes extracted photometry. From this directory run the following to rebuild the statistics, plot and basic tests. The forecast calculation uses the [same hashed spectral responses and CALSPEC Vega](../magnetic/physical.py) and fetches them if absent.

~~~sh
python analyze.py
python predictive.py
python diagnostics.py
python relative.py
python plot.py
python verify.py
~~~

For a full pixel replication run the following first. The image and PSF transfer totals 712 MB, plus a small catalog query. Use one process at a time. The downloader spaces requests by at least six seconds and backs off on errors. All raw products stay in the ignored local scratch directory.

~~~sh
python prepare.py
python retrieve.py
python extract.py
python additive.py
python detector_check.py
python combine.py
python edge.py
python show_repeat.py
~~~

Then repeat the statistical commands and run `python verify.py --pixels` to check file digests and repeat the fits after replacing every excluded target core by an artificial extreme value. The separate synthetic test includes a sky gradient, centroid shift, close neighbor, masked detector defect and a repeated scan.

This work uses data products from WISE, a joint project of the University of California, Los Angeles, and the Jet Propulsion Laboratory/California Institute of Technology, funded by NASA. It uses NASA/IPAC IRSA and the AllWISE Source Catalog.
