# Too few precise four-mode clocks

**Stopped at the [published precision gate](forecast.md).** Of 59,225 source IDs in the [Hey & Aerts peak lists](https://doi.org/10.5281/zenodo.12578015), 14,043 had at least one quartet with the specified shape. Only **115** met the planned precision requirements, below the minimum of 500. No pairs of real stars were compared and no radial velocities were retrieved. This gives no upper limit on the prevalence of shared patterns.

The full lists cover 256 IDs outside the 58,970-row ranking. We used the lists directly and counted distinct sectors from the classification file, assigning one to 559 missing IDs. Of the 14,043, 7,764 had only one effective sector. Even with arbitrarily strong peaks, the adopted 0.01/T frequency floor puts a single sector's best possible span error at **23.34 km/s**, above the 15 km/s cut. The optimum endpoints are 10.44 and 22 cycles/day. The assumed frequency floor sets this limit.

The velocity precision depends strongly on the error model. Halving all period errors would admit 664 stars, doubling them would leave 20. The weakest raw peak is only a noise proxy. In 54,044 of 56,036 nonempty raw lists, the final peak has false alarm probability above 1%. All four peaks in each of the 115 best qualifying quartets individually pass 1%. Neither this cut nor combination cleaning establishes that the modes are independent.

For already selected quartets copied with a +100 km/s shift, the frozen numerical match recovered 9,073 of 10,000 synthetic pairs under nominal independent Gaussian noise. Doubling the actual scatter while keeping the scoring errors fixed reduced recovery to 4,584. These trials omit blending, changes in mode amplitudes, rank selection and mode loss.

Run `python -m unittest` and `python screen.py` here using the repository dependencies. The script checksums four Zenodo files in `scratch/` (about 141 MB). Tests check the frequency floor, covariance, velocity sign and pair index against direct enumeration on synthetic data.
