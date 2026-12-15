# Covering the circular velocity uncertainty of HD 219134 b

**A bank of 59,411 orbits retained a median 86% of integrated line power on the third target scan of each date.** A single nominal orbit retained 10%. We selected the orbit and a single reference frequency using only the first two target scans of each date in a noiseless simulation. No radio powers entered the design or the test.

## Independent simulations

We drew 1,000 circular orbits from the [nominal ensemble](../velocities/model.py), including its stellar radial-velocity covariance, inclination, mass, perspective and transit errors. Each used a uniform reference frequency within ±100 kHz of the stated center. Both bands share the same draws and offsets. Trial frequencies were 10,000 bins spaced 20 Hz apart, including the low edge and excluding the high edge. Each trial kept one frequency and one orbit throughout.

| Center, MHz | Template | Power in the last ON scans | Relative S/N in the last ON scans, median [5th, 95th percentile] | Relative S/N on the separate ninth date |
|---|---|---:|---:|---:|
| 1420.495 | Nominal | 10.0% | 0.185 [0, 0.461] | 0 [0, 0] |
| 1420.495 | Bank | 86.0% | 0.879 [0.825, 0.932] | 0.715 [0.352, 0.974] |
| 1665.500 | Nominal | 10.0% | 0.178 [0, 0.452] | 0 [0, 0] |
| 1665.500 | Bank | 86.1% | 0.883 [0.828, 0.935] | 0.722 [0.361, 0.977] |

Each integration has unit line energy distributed uniformly between the exact Doppler endpoints with a one-channel width floor. Power is the mean fraction of that energy inside the model rectangles. Relative S/N is the normalized inner product of all true and model rectangles in white noise. Its square is a separate quantity, with median 0.779 in the 1665.500 MHz bank holdout. The search model uses the exact scan midpoint and a constant slope from the endpoints.

[All metrics](overlap.json) include a separate fit to all 24 ON scans. In that fit the median absolute center error across integrations was 19.6 Hz at 1420.495 MHz and 23.2 Hz at 1665.500 MHz. The largest error in a realization had a median of 0.31 integration widths in each band. Every integration stayed within half its width in 91.9% and 92.1% of draws. The bank provides statistical coverage with weaker tails. The [additional date](extra.csv) lies 82 days before the main campaign and has a single 31-integration target scan. We extrapolated to that scan with no reselection.

We used the injected trajectory to shortlist 32 nearby templates, then maximized noiseless S/N over those and the frequency grid. Under 0.3% of winners ranked below the first 16 neighbors in the main fits. Rectangular overlap is piecewise linear in the intercept for fixed widths. We compared the better lattice endpoint of each linear segment and rescored using the exact trial widths. A [brute-force check](checks.json) of 48 cases, including band edges, agreed to 3 × 10⁻¹⁰ in S/N. Near-neighbor selection can miss a better geometric match. Noise, interference, interpolation and the trials cost of **594 million correlated orbit-frequency pairs** can substantially reduce actual recovery. The simulation does not estimate a detection probability.

## Bank geometry and drift

The three coordinates are projected relative orbital speed and offsets to the [Spitzer](https://arxiv.org/abs/1703.01430) and [TESS](https://doi.org/10.3847/1538-3881/abcd3d) transit epochs 530 periods apart. The [velocity model](../velocities/findings.md) gives nominal speed 133,955.63 m/s. Local scales are 926.20 m/s from mass and inclination, and 141.60 and 126.68 s including independent 120 s timing floors. For circular motion, one effective mass at fixed inclination reproduces both projected speed and the light-time term. All fitted spectroscopic parameters of the templates are nominal.

We differentiated frequency at the 24 target scan midpoints, removed the common frequency direction and weighted squared residuals by inverse sweep width cubed. This emphasizes errors relative to width and gives narrow sweeps greater statistical weight. Singular values of 12.31, 3.44 and 0.35 widths per standardized displacement show why equally spaced transit errors waste templates. Along each rotated axis z we use the chart s × integral from 0 to z of exp(−0.32 u²/2) du, with s its singular value. A body-centered cubic lattice of pitch 0.31 in this chart, clipped at radius 3.35 in standardized coordinates, concentrates points near the center. A separate [linear pilot](pilot.csv) explored weights and density using 2,048 Gaussian draws. At about 30,000 templates the pilot median S/N was 0.856 versus 0.881 at the chosen density.

| Center, MHz | Nominal ON slopes, Hz/s | ON sweep in 18.254 s, Hz | Maximum slope change in a scan, Hz/s | Maximum midpoint curvature, Hz |
|---|---:|---:|---:|---:|
| 1420.495 | −13.77 to +13.39 | 65.8–251.4 | 0.102 | 3.72 |
| 1665.500 | −16.15 to +15.71 | 77.2–294.7 | 0.120 | 4.36 |

The last two columns cover the entire bank and bandwidth. [Per-scan bounds](drift.csv) include OFF pointings. The change in slope uses eight times the midpoint deviation from the chord divided by duration, exact for a quadratic. A quadratic through all three points tracked the simulated integration boundaries to within 0.002 Hz. Using it after selection barely changed median S/N. For a scan centered in time, a 0.05 Hz/s rate grid contributes at most 3.66 Hz of additional endpoint error from rounding to the nearest rate. The longer ninth target scan would have a 6.97 Hz rounding bound at this spacing. The table excludes rotation of the emitter, clock instability, eccentricity and timing shifts beyond the assumed model.

## API

From the repository root with Python, NumPy, SciPy and Astropy, the following uses only the committed [headers](../eight/headers.csv) and [velocity model](../velocities/).

~~~python
from bank.basis import KEYS, TIMES, parameters, iter_batches, predict

for idx, pars, q in iter_batches(batch_size=256, start=0, stop=None):
    received_hz = q * 1665500000.0
    drift_hz_s = (q[:, :, 2] - q[:, :, 0]) * 1665500000.0 / (16 * 18.253611008)
    break

one = predict(parameters()[[0]], TIMES)
~~~

Indices are zero-based, stop is exclusive and index 0 is nominal. Parameters have shape (B, 3) with speed in m/s followed by the two timing offsets in seconds. The multipliers q have shape (B, 48, 3) in KEYS order from s00_0 through s07_5. The final axis corresponds to exposure start, midpoint and end. TIMES contains GBT MJD UTC. Positive drift means rising physical frequency despite the descending channel axis. predict(pars, times) accepts arbitrary time arrays and returns shape (B,) + times.shape, always in the HD 219134 direction. Multiply by reference frequency directly, without dividing by the first value.

Run the following inside this directory. The ignored cache stores about 69 MB of synthetic model ratios. No archive access is needed.

~~~sh
python design.py
python overlap.py
python verify.py
~~~
