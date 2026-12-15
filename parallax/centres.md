# Where did the two brightenings occur?

Run `python centres.py` with NumPy, SciPy, Astropy, pandas and Requests. This
diagnostic uses only the 13 original exposures around each of the two
2018-08-17 events. All had zero quality flags. The images are checked against
the published hashes. The four nearest [Sector 1 response grids](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0001/)
are interpolated for each detector position. Propagate [Gaia DR4](https://gea.esac.esa.int/archive/)
positions using the listed proper motions, taking missing motions as zero.

After subtracting each frame's outer median, subtract the median image of the
12 surrounding frames. Fit a point source and tilted sky plane inside a
4.2-pixel radius, starting at the brightest residual. Offsets in [centres.csv](centres.csv)
are in arcseconds. The signals fall **1.77″ and 2.75″ from the Gaia targets**
and 12.66″ and 21.76″ from their closest catalogued neighbours. Separate
before and after templates give similar offsets. A check using the median
offset of five and four relatively isolated field stars gives 0.34″ and
1.73″. These small samples cannot calibrate chromatic errors. The 2.5-pixel
apertures contain ten and five additional Gaia positions, respectively.

Inject the fitted signal separately at the target and nearest neighbour in
each surrounding exposure, leaving that exposure out of its own reference.
In the second field, four of 12 controls lock onto residuals near a bright
star 96″ away in both trials. The largest absolute pixel residual there is
99.5 electrons/s in the controls and 3.5 in the event frame. Omitting these
four controls as a diagnostic shifts the event offset to 2.24″ and its fitted
rate from 82.5 to 81.8 electrons/s. With a 2.8-pixel fitting radius, all
injections in both fields land closer to the intended source. Controls share
reference data and omit additional shot noise. The locations favour the Gaia
targets, with unresolved blends still possible.
