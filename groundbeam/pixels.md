# Localization diagnostic

Before opening target pixels, retain all 40 covered rows in [dr24.csv](dr24.csv).
Use only the two bracketing TESS cadences and unflagged data 1–6 hours
on either side for each reference. Check times, aperture sums and pointing.
Subtract a per-pixel local trend including the two pointing corrections.
Fit a positive circular source (Gaussian σ = 0.9 pixel) plus tilted sky to
each difference image and their mean. Search the stamp without a target
prior. Compare the mean with the two one-sided references and the quiet star.

Use the pointing-corrected WCS and cached ZTF PSF detections. Report the
distance to the matched detection and any closer neighbour. Count positional
agreement within half a TESS pixel for a mean fit of at least five noise
scales. Flag offsets over a pixel and disagreements over a pixel between
the two individual fits. Keep weak, failed and ambiguous rows visible.

Measure random scatter by injecting a fitted pair on the ZTF position in
disjoint quiet pairs, including shot noise. Compare against propagated errors
and local scatter. The model omits colour-dependent image shapes and cannot
exclude unresolved blends or uncatalogued sources. Multiple exposures of one
flare share data. This check does not change the original predictions.

## Results

All [40 mean positions](pixels.csv) met the half-pixel criterion. The median
separation was 2.32″, the maximum 6.92″. No pair split by a full pixel.
Eight positions also had another ZTF detection within half a pixel. At node
204, the mean signal was only 5.08 noise scales. The later reference alone
gave a 0.82-pixel offset.

**Node 180 was ambiguous in TESS.** The mean lay closer to a neighbour than
to TIC 352239584 (0.226 versus 0.326 pixel). ZTF resolved two sources 9.13″
apart. Before local calibration, the [target](dr24.csv) brightened by
196.16% ± 3.58% and [neighbour 827101100009396](dr24_controls.csv) by
10.09% ± 2.42%.

An exploratory [seven-star recalibration](resolved.csv) excludes both from
the reference. The neighbour contributes only 3.34% as much additional
ground-band light as the target. Its 3.18-scale residual is modest. Three
of [274 other nights](resolved_nights.csv) gave at least as large an absolute
score. The unknown colours and [crowding](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_extended_cautionary_notes.pdf#page=7)
limit extrapolation to TESS.

The fits recovered 5,844 of 5,848 injections within half a pixel. Yet 22
measured offsets exceeded their own simulated 95th percentile. The ideal
Gaussian understates real positional errors. As an additional check, injecting
the closest alternative in the eight crowded cases led to 16 of 1,174 fits
nearer the target.

Run `python pixels.py` after the [ground replay](replay.md). It reads cached
ZTF catalogues and [TESS pixel subsets](pixels_files.csv) by HTTP byte range.
