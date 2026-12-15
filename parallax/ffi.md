# TESS full-frame cutouts

Run this example from `parallax/` with NumPy, Requests and Astropy. It uses
one arbitrary sky position in Sector 1.

```python
import numpy as np
from astropy.wcs import WCS
from ffi import cutout

d = cutout(1, 1, 1, 1341.03182, 319.46, -41.41, errors=True)
assert np.array_equal(d['index'], np.arange(5445, 5458))
assert abs(d['time'][6] - 1341.03182151) < 1e-8
assert d['sha256'][6] == '99c56f058df43da2896d5e1c4924894dee09638bda7a981d3f2e5ffca731d78a'
w = WCS(str(d['wcs'][6]))
np.testing.assert_allclose(w.world_to_pixel_values(319.46, -41.41),
                           [d['x'][6], d['y'][6]], atol=1e-6)
```

Supply sector (1–19), camera, CCD, spacecraft TDB in days from JD 2457000,
and ICRS degrees at the observation epoch. The nearest full mid-exposure
occupies row 6. Six earlier and six later frames may cross gaps. Check
`start`, `end`, `time`, `index` and `quality` before using them. The file
name only brackets the time. We subtract the reference pixel's `BARYCORR`
from both FITS endpoints. The returned `barycorr` is in days. Full frames
require 900 integrations and an elapsed duration within 3 s of 1800 s.

- `flux` and `err` have shape (13, 21, 21) in electrons per second, including
  sky in the calibrated flux. With `errors=False`, `err` is NaN.
- `mask=True` marks invalid pixels, off-detector regions and missing data.
  The original frame-level `DQUALITY` is separate in `quality`. Frames with
  failed WCS have an empty `wcs`. Missing neighbours at a sector edge also
  have `index` and `quality` set to −1 and missing times.
- `x,y` are zero-based cutout coordinates. Add `x0,y0` for full-frame
  coordinates. Array indexing is `[frame, y, x]`. The WCS retains SIP distortion.
- `url` points to the [MAST product](https://archive.stsci.edu/missions-and-data/tess/data-products).
  Each SHA-256 covers the primary and calibrated image FITS headers with
  padding, followed by the in-bounds calibrated pixels and, when requested,
  their uncertainties in big-endian float32 row order.

The cache under `scratch/ffi` stores headers, file lists and cropped pixels.
Four workers read HTTP ranges. The example transferred 4.95 MB of ranges.
The [MAST cube](https://stpubdata.s3.amazonaws.com/tess/public/mast/tess-s0001-1-1-cube.fits)
provided a separate layout check. Its 13 flux/error pairs at each of the
two opposite diagonal corners and the centre matched exactly.
