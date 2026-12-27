# Palomar and TESS measurement notes

The [plan](plan.md) fixed the selection, tests and decision thresholds. The [queue](queue.csv) and [opportunities](crossings.csv) are the original files identified by hash in that plan. The [24 predictions](nominations.csv) were frozen on 27 December 2026 at 12:02:59 UTC before requesting TESS photometry. Their SHA-256 digest is `c0208d22194026e83a18b57a16a4c0bd5481b77ef2ab9c6bf64678f976bb1d61`.

## Survey opportunities

The [metadata query](inventory.py) used the g and r filters and exposure INFOBITS ≥33554432, a numerical cut on the whole image flag word. It does not imply a particular bit is always present. Nominal TESS dates and a nearby two-minute target approximate the field of view. Actual image coverage is checked separately. For each of 84 chosen detector quadrants, [ground.py](ground.py) streams one verified [IRSA Parquet file](https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/) into memory in batches. The sample uses only g because that filter won the metadata ranking in every selected quadrant.

Quietness, isolation and the clean-dip veto are evaluated within each ZTF light curve and its quadrant. The 30 arcsec isolation check uses sources measured at least ten times with clean flags and acceptable errors. A companion across a quadrant edge, a resolved source missing from that catalog or a very red source can escape it. A one-arcsec positional match joins overlapping target detections for counting and for the recurrence veto on flagged losses. The search cannot establish aperiodicity or exclude other losses outside these opportunities.

[DR24 sections 9–12](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf) describe the two flag systems, truncated heliocentric times and limitations of magnitude errors. With the exposure start in UTC plus 15 s, the largest timing mismatch among associations was under 0.46 s. Missing detections include coverage losses. They are never counted as zero flux.

## Measurement and controls

For magnitude m relative to its clean median m₀, the flux ratio f is 10 raised to −0.4(m − m₀). The working variance is the clean robust flux scatter squared plus (0.4 ln(10) f σₘ)². Every scatter estimate uses 1.4826 times the median absolute deviation. The comparison stars pass the quietness and measurement cuts. They need not be isolated. Up to 12 nearest eligible stars within six arcmin supply the median M and scatter S. The uncertainty of M is √(π/2N) times the larger of S and the median comparison error.

The [selector](nominate.py) divides M − f by the quadrature sum of target and comparison-median errors. It reports depth 1 − f/M. These are working errors and do not account for all cloud or calibration effects. Both signs use the same cuts on comparison stars. For injection tests, each observed target flux is multiplied by one minus the imposed depth, keeping its magnitude error, comparison stars and other visits fixed. No missing detection is recovered by construction. The [matched brightness check](context.py) was added after the selection. It compares with other supported targets within 0.25 mag on the same exposure, including other selected quadrants. It changes no predictions.

## Independent image test

[Movie extraction](movie.py) uses a 21 × 21 pixel field. For each frame, subtract the catalog barycentric correction to recover the spacecraft midpoint in TDB. Add the delay projected toward the ZTF position from the [JPL Horizons TESS trajectory](../../footprints/vectors.csv) interpolated with positions and velocities. The ground prediction uses the Palomar site and the same direction. This tests an arriving wavefront, with no free timing shift.

[Photometry](aperture.py) sums pixels whose centers lie within 1.5 pixels of the target and subtracts a median sky from radii 3–5 pixels. At most three independent peaks in the sector median field provide controls. They must be over 4.5 pixels from the target and each other. At least two controls need valid fits. All valid controls must be within three working errors of zero fitted depth.

A mean of the two flank medians estimates the baseline. Each sample error is the larger of its propagated formal error and the robust scatter around the flank medians. A weighted amplitude fit uses the exact fractional overlaps with ideal 200 s integrations, including a common error for the estimated baseline. The two nearest bracketing exposures must be adjacent within 2 s of the nominal cadence. A fitted difference image uses the same coefficients. Within three pixels of the target, take the strongest deficit and centroid its positive half-height core within 1.5 pixels. Require the centroid within one pixel of the prediction.

The score is the smaller of the box significance and twice the weaker bracket significance. The upper rank includes the prediction and all ties among supported trial times at the same within-cadence phase. The primary threshold is 0.05/17. Scores at nearby offsets overlap, so the rank is an empirical screening rule. A separate [injection test](injections.csv) samples up to 192 supported offsets per movie, more than 20 cadence indices from the prediction. It inserts a loss of measured aperture light with a centered Gaussian profile of width 0.75 pixels, retaining actual residuals, baseline and comparison checks. This idealized test omits changes to photon noise and onboard cosmic-ray rejection. A blended star can contribute much less than the measured aperture light.

## Field identification

A [post-selection query](neighbors.py) of Gaia DR3 finds a source within 0.15 arcsec of each primary position. The 47 arcsec cones use the published catalog coordinates at their reference epoch. The first five successful queries used ESA and the rest used VizieR after repeated server errors. Relative red magnitudes help identify possible contamination, especially at prediction 17 where a brighter source sits 30.3 arcsec away. They do not model the TESS response, missing colors or light spread across the aperture edge. These data change no decisions.
