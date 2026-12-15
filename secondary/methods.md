# Measuring HD 202410 B with SPHEREx

The [thermal forecast](protocol.md) was recorded in commit `39661bc`. The [supplementary forced-position check](faint_plan.md) was added in `0f06f4c` after inspecting part of the brighter control set. Both were public before obtaining any SPHEREx measurements of HD 202410 B. The [neighbour search](neighbor.md), [WISE time series](motion.md) and [W2 location tests](w2.md) were already available by the time the target images were opened.

## 1. Observations

The system consists of Gaia DR3 6790307049748417792 and 6790307118467895040. We call them A and B. B has Ks = 10.630 ± 0.022 and BP − RP = 2.682. We found 91 DR1 and 38 QR3 [spectral images](selection.csv) of this field on detectors D5 and D6. These are all the matches in the two detectors returned for the propagated position. The [release guide](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-releases/) assigns surveys 1 and 2 to DR1, then surveys 3 and 4 to QR3. The calibrations are related. We keep the releases separate.

The [archive checks](coverage.csv) returned no nearby pointing centres in seven ESASky tables. The cones cover MIRI, Herschel, ISO and AKARI pointed observations. This is a search for centres. An extended map could include the source despite a distant centre. The earlier [Spitzer query](../twins/spitzer_coverage.csv) returned no matches either. These results yield no photometric limits.

## 2. Measurements

We project both Gaia positions to mid-exposure, including annual parallax and linear motion. A and B are about seven SPHEREx pixels apart. We fit them separately with the [control pipeline](../colour/photometry.py). Each fit uses the supplied effective point spread function nearest the detector position and a local inclined sky within 3.55 pixels. The image pixel area comes from the local celestial coordinates. We use the wavelength at the predicted position rather than a detector-wide average. See the [IRSA ePSF tutorial](https://caltech-ipac.github.io/irsa-tutorials/spherex-psf/) and [pixel flags](https://irsa.ipac.caltech.edu/onlinehelp/spherex/spherex/sp.html).

* The main measurement fits the centroid. We use finite data with positive variances and allow only the known-source flag, bit 21. We require at least 23 usable pixels, an initial retained profile weight of at least 0.8, a converged fit, fitted weight above 0.90, both coordinate shifts under 0.45 pixel, a robust residual scatter below four noise units and fitted signal-to-noise above 30.
* The [forced fit](spx_forced.py) fixes the centroid at Gaia. It requires at least 23 pixels and nominal profile weight of at least 0.90, with no cut on brightness or the fit residual. It preserves negative fitted flux. The same change is applied to the comparison stars. For signed data the spectral smoother uses the inverse hyperbolic sine of the numerical value of Fν λ² in mJy μm² and inverts it after fitting. At these stars' typical fluxes this is almost equivalent to a logarithm. One accepted control exposure at 5.012 μm is slightly negative, outside the scoring interval.
* Alternative fits include centroid offsets from A, a lower signal-to-noise cut of 10 for B and stricter quality criteria for both free fits and controls. The latter require retained weight above 0.97, each centroid shift below 0.3 pixel and robust scatter below two.

## 3. The stellar reference

The [20 controls](../colour/targets.csv) are other M stars selected for [a separate study](../colour/findings.md). We excluded that study's target, LHS 1817. The controls are systematically brighter and redder than B. Scaling only by Ks can make the expected flux too large. We estimate the difference with a [Gaia Catalogue of Nearby Stars](https://doi.org/10.1051/0004-6361/202039498) field excluding the catalogue's candidate systems and our comparison list. We kept 70,192 nearby likely M dwarfs after [quality cuts](stellar.py).

For each comparison and B, take the median Ks − W2 among the 250 closest field stars in BP − RP and absolute Ks, using scales 0.08 and 0.35 mag. [These medians](stellar.csv) are 0.284 for B and typically 0.331 for the comparisons. We multiply each Ks-scaled control by 10 raised to 0.4 times the difference between B's and the control's estimated colour. This changes the reference by roughly −4% in both detectors. W2 supplies a broad colour correction. It cannot predict small differences in molecular bands. The measured W2 flux of B itself never enters this colour fit.

The [spectral estimator](../colour/spectrum.py) smooths the individual stellar measurements on a scale of 0.045 μm with equal base weight per star, robust residual clipping and an explicit median normalization in the scoring interval. Each reported flux ratio is a median of individual observed-to-predicted values at their own wavelengths. Each detector requires at least seven acceptable in-band exposures. A comparison star is scored against the remaining stars. Sensitivity checks use the ten bluest controls, remove a control near a bright neighbour, omit the field correction or add J − Ks or apparent Ks to the matching variables.

We also tested an independent [IRTF spectral library](https://irtf.ifa.hawaii.edu/~spex/IRTF_Spectral_Library/index.html) sample of 15 M0–M5 dwarfs ([Rayner et al.](https://arxiv.org/abs/0909.0818), [IRSA634](https://doi.org/10.26131/IRSA634)). Twelve have useful data in both 3.92–4.15 and 4.57–4.96 μm. Ground-based absorption leaves gaps, especially near 4.2 μm. The [spectral window check](irtf_windows.csv) takes local medians within 0.022 μm where there are at least ten useful spectral samples and compares the same wavelengths after scaling by synthetic Ks. We require four measurements per restricted window. This supplementary comparison cannot define the target's subtype or set a precise absolute flux.

## 4. Conditional signals and image tests

The [original W3 calculation](../companion/thermal.csv) fixes the amplitude of each extra blackbody by its response-integrated W3 flux. The approximate planning continuum is replaced by the empirical spectrum. For the main model, integrate the extra spectrum through the [2MASS Ks response](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=2MASS/2MASS.Ks) relative to [CALSPEC Vega](https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits). If an initial model contributes fraction k of observed Ks and the W3 photosphere to excess ratio is Q, scale the added component by 1/(1 − kQ). Reduce the inferred star by the newly assigned Ks contribution. This conserves the total Ks and W3 signals assuming the extrapolated stellar colours and a persistent emitter. The raw forecast ignores the change in Ks.

* [Spectral injections](tested.csv) use the observed wavelengths of each omitted control. A separate noise simulation adopts each control's measured nuisance amplitude and adds the individual target fit errors at the actual wavelengths with 1,000 draws per star. It preserves the selection and treats the errors as Gaussian. It omits correlated calibration, masking changes and time variability. Simulated tail fractions are conditional sensitivities.
* [Spatial injections](injected.csv) add the raw forecast at three positions on the measured pixels of B. The co-moving position uses A's measured centroid offset where possible. The other positions are the old 2010.5 sky location of B and the nominal southern neighbour. Refit with the original variance and masks. These tests quantify recovery and shifts of the fitted centre in the presence of the actual light of B.
* [Faint-source tests](mock_results.csv) use 12 [sky positions](mock_sites.csv) at the radius of B from A. These are rotations by 45° to 315° in 15° steps, requiring at least 18″ from AllWISE sources brighter than 15.5 in W1 or 15.2 in W2. Some fainter sources can remain. We add the comparison spectrum at each local wavelength with optional 600 K or 1000 K components. An approximate source-noise term comes from B's core variance above the sky in each exposure. We apply the same random draws across the different injected models. This diagnostic uses a common profile for injection and recovery. Overlapping apertures, shared backgrounds and an imperfect noise model can make it optimistic. Each location counts once per detector and release.

The [mock summary](mock_summary.csv) measures fractional error against total injected light. The [position test](mock_location.csv) projects the median of each coordinate onto the direction of the median shift induced by adding the corresponding source on the real pixels. Both the unmodified B centroids and all simulated source locations use this common direction. Positions are in arcseconds. The shifted simulation includes the change in Ks normalization. Small differences from the raw shift expected in B's pixels are therefore possible. The first simulation used shifted positions at 1000 K. We added the same simulations at 600 K after seeing the fluxes. Both temperatures were already included in the original direct injections on B.

## 5. Additional checks

These are exploratory. We added the following colour and profile tests after seeing the DR1 D6 images.

* [Alternative stellar normalizations](anchors.csv) transfer the same 20 spectra using only G, J or H magnitudes of each source, or the median predicted W2 magnitude from those three estimates. The GCNS field uses the same cuts with a 0.06 mag error ceiling for H when used. Match on BP − RP and **absolute magnitude in the respective band**, then predict W2 from its median colour. Scale each observed comparison spectrum to the [predicted W2 magnitude](anchor_stars.csv) of B. The Ks row repeats this calculation with GCNS photometry as a check on the primary method. The controls and reference field remain shared across bands.
* [Two-source fits](pair_summary.csv) use the measured offset of A as a common registration. At each tested secondary position project its point-source template and the data off the main stellar profile and inclined sky, weighting by inverse variance. Fit a common signed coefficient over exposures, expressed as a fraction of the predicted stellar continuum. At least seven images with acceptable A and B fits are required. The alternative model centres B at its free fit and allows both stellar-profile derivatives as nuisance terms. This absorbs some mismatches at the cost of sensitivity, especially at the old sky position. The second source remains anchored to A in both models. The tabulated response substitutes the measured B shift for A's shift in the injected template. A perfect model with A's registration would yield unit response by construction. The formal error assumes correct variance and independent pixels.
* [Sky rotations](pair_angles.csv) compare the same fit at 24 angles with an identical separation from the predicted Gaia position. A [profile check on the 20 controls](shape_controls.csv) uses the fitted centroid itself as the anchor, allows the two profile derivatives, normalizes by each single-star flux and tests a fixed sky geometry from epoch 2025.85. It can probe directional profile errors but loses first-order information on position. Both sets of rotations share pixels and overlap strongly. Fitted coefficients can be negative.

After seeing both DR1 bands and part of QR3, we also fitted a [spectral slope](tilt_summary.csv) free of a shared normalization. Write the measured-to-photosphere ratio as a free constant plus a free amplitude times the predicted fractional excess at each wavelength. An amplitude of zero is a constant residual, and one gives the full predicted wavelength dependence. Each detector has equal total weight. We fit by iteratively reweighting with a pseudo-Huber loss at 3% scale. The table also gives unmodified least squares and its nominal error assuming independent measurements. The latter is a noise estimate for the linear fit only. Adding one predicted shape to any [control star](tilt_controls.csv) increases its fitted amplitude by exactly one. Differences in stellar spectra, offsets between detectors and their different observing times can still affect this statistic. At low temperatures the slope is effectively unmeasurable.

The [4.80 μm comparison](external_edge.csv) applies the [LHS 1817 diagnostic](../edge/protocol.md) using those original 20 stars without any field-colour correction. It was added during acquisition. B is outside that study's test sample and was selected for its W3 colour. Each spectral side needs three measurements and their joint interval needs seven.

## Reproduce

Use the repository Python environment and the previous [twins](../twins/findings.md#reproduction), [companion](../companion/findings.md#reproduction) and [colour](../colour/findings.md#reproduction-and-credits) tables. The complete raw rerun needs the comparison-image cache from `colour/collect.py`, the GCNS inputs from `twins/fetch.py` and field data from `companion/fetch.py`. From this directory run the following.

```sh
python coverage.py
python forecast.py
python stellar.py
python irtf.py
python spx_data.py
python spx_fit.py
python spx_score.py
python spx_forced.py
python spx_mock.py
python spx_diagnostics.py
python spx_recovery.py
python spx_pair.py
python spx_shape.py
python spx_tilt.py
python anchors.py
python spx_figure.py
python verify.py
```

For table-based measurement checks run `python spx_score.py`, `python spx_forced.py --score`, `python anchors.py --score`, `python spx_recovery.py`, `python spx_tilt.py`, `python spx_figure.py` and `python verify.py`. The spectral models require the Ks and Vega reference files, fetched automatically when unavailable locally. Raw images and cached fits are kept under `scratch/`. Use an empty cache to recompute pixel measurements. The [manifest](manifest.csv) records the exact cutouts and checksums from this run. Archive responses and metadata can change.

This work uses data from the SPHEREx mission, provided by NASA, the Jet Propulsion Laboratory and Caltech via the NASA/IPAC Infrared Science Archive. The spectral images are [DR1](https://doi.org/10.26131/IRSA678) and [QR3](https://doi.org/10.26131/IRSA662).
