# Two routes to the same pixels

IRSA went offline after 393 cutouts. [NASA’s public S3 archive](https://irsa.ipac.caltech.edu/cloud_access/) carries the same Level 2 FITS files. [Read](cloud.py) just the required rows, compressed flag tiles and calibration tables. Translate the reference pixel without resampling.

In [eight comparisons](cloud_check.csv) spanning both releases, all 5,408 pixels matched in image, variance and flags. The effective point spread functions and wavelength tables matched byte for byte. Relative fitted flux differences stayed below 6 × 10⁻¹⁰.

Use `python cloud.py` with [the frozen selection](selection.csv) to resume or run from scratch. Use `--check` with the original eight IRSA cutouts in the cache.
