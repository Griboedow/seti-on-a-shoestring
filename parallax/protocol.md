# A flash at one spacecraft only?

A beam from another star could illuminate Gaia and miss TESS near Earth. An ordinary stellar flare should illuminate both. The [Gaia team](https://arxiv.org/pdf/2612.02744#page=13) matched six TESS flares by time and explicitly left amplitudes untested. We skip the catalogue match. We found no test of a **missing minimum fluence in contemporaneous full-frame images**, including stars outside the TESS flare lists.

1. Screen the [Gaia DR4 flare table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_flaring_star.html) against TESS times and footprints in sectors 1–19. Correct clock scales and light travel. Use the actual Gaia CCD sequence to bound the duration of a sustained flash. Require a positive RP excess.
2. Model a smooth optical continuum and allow for [TESS frame rejection](https://heasarc.gsfc.nasa.gov/docs/tess/TESS-CosmicRayPrimer.html). Freeze the best expected TESS signals before reading target images. Measure local noise and the recovery of simulated flashes.
3. Flag a deficit only if the expected minimum signal is ≥5 noise scales, measured flux falls ≥5 scales below it and the same injected signal is recovered. Check contamination, Gaia outliers and timing before interpretation.

Short or spectrally unusual flares, blending and telescope response can all break this conditional prediction.
