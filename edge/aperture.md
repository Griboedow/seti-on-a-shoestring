# Does the rise depend on the image fit?

None of 85 new comparison stars reached the [full-release contrast](thresholds.csv) of LHS 1817. Three had a brighter outer pixel relative to the core. Two individual seasons exceeded both thresholds. We chose the split after seeing the target.

The [previous fit](../colour/photometry.py) used the instrumental point-spread function (PSF). [IRSA](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/psfhdrerr.html) describes an older PSF header problem in QR1 and QR2. We use [DR1 and QR3](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_dr1.html). We found no published test comparing the same break in this binary and nearby stars without PSF weights.

Sum unflagged pixels in a 2.25-pixel aperture centred on the predicted stellar position. Subtract the median sky at 4–7 pixels. Require complete aperture coverage. Build a fresh reference from the same 20 stars and apply the original cuts. Also try 1.75 and 2.75 pixels. Compare against the PSF results restricted to the same images. Examine the two strongest comparison stars and the two strongest individual seasons. This is a robustness check on known images.
