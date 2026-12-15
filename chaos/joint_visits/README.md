# Later TESS visits for the joint optical search

The [joint search](../joint_optical/protocol.md) needs a sample outside the earlier optical holdouts. We selected **272 distinct targets** from pointing metadata. The 694 stars in the [original discovery list](../../sync/manifest_discovery.csv) include 248 in the [earlier follow-up](../../sync/manifest_holdout.csv). Among the other 446, we found 1,372 qualifying later visits to 272 stars. Use the latest sector for each star and retain any failed retrieval in the denominator. The remaining 174 stars lack a suitable later visit in this cross-match. The new list is also disjoint from the [planet-host sample](../../facets/early_files.csv) and [earlier comparison stars](../../sync/manifest_controls.csv).

## What was selected

The [pointing subset](visits.csv) retains the discovery sector and all subsequent rows per target in the original [TESS and Gaia cross-match](../../sync/predict.py). The parent [selection rules](../../sync/protocol.md) cover [MIT two-minute target lists](https://tess.mit.edu/public/target_lists/target_lists.html) through sector 96, observing spans and astrometric quality. The column `star` is the row index in that project's filtered Gaia table. Require the same index and TIC ID at both visits. Camera and detector may change between sectors. The camera and CCD in [selection.csv](selection.csv) refer to the later visit. Neither the brightness measurements nor the crowding in that visit enter this choice.

The [acquisition lock](lock.json) pins the selected visits, product naming patterns, acquisition scripts and the [discovery checkpoint](../joint_optical/lock.json). It provides a reproducibility check with no external timestamp. The [manifest](manifest.csv) identifies [SPOC two-minute light curves](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html) on the MAST public S3 mirror. The downloader checks the TIC, sector, camera, CCD, time reference, cadence duration and ordering. The SHA-256 covers the downloaded FITS bytes. The local reductions retain scalar identity fields and the source digest.

**271 of 272 requested light curves were available**, totalling 526,671,360 FITS bytes. The [product list](missing.xml) for TIC 408586952 in sector 71 contained only two target-pixel files. Its planned light curve remains a missing observation. We did not replace the target, switch sectors or extract a new flux series from pixels.

## Reproduce

Run `python select_visits.py` to verify the sample from the compact pointing subset. The optional `extract` argument regenerates the subset and the chosen pairs from `sync/cache/crossmatch.csv.gz` if that upstream cache is present. The [patterns](patterns.csv) list one filename template per selected sector, copied from the original sync archive cache.

With the [project environment](../../requirements.txt), run `python fetch.py fetch` to retrieve the fixed products into this directory's ignored scratch folder. It retries unsuccessful requests twice and never substitutes another sector. Run `python verify.py` for the offline audit or `python verify.py --cache` to check identities and array dimensions in the local reductions as well.
