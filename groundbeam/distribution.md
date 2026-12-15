# Ground archive fallback

The first IRSA light curve request took over a minute without returning a row. Before viewing the measurements, adopt the same [DR24 distribution check](../arrivals/checks.md) used for the two-star study. Use this route for all forecasts, reporting native matches separately when available.

Match detections in each exact [IRSA image catalogue](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_metadata.html) back to its reference objects. Require uniqueness within 1.5″ and one good epoch within a second of the predicted heliocentric time in [SNAD DR24](https://db.ztf.snad.space/api/v3/help). Compare with at least 20 visits in the surrounding year, excluding the central day on each side. Subtract the median change of three to eight nearby stable stars in the same exposure. Keep the original thresholds. Multiple exposures of one flare share light and comparison data.
