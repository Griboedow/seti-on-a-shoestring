# LHS 1817 • Inputs, model and independent checks

The [findings](findings.md) separate the [forecast](forecast.md) from the later tests with flexible stellar surfaces. The code uses SI internally for dynamics, solar masses and radii at its interface, km/s for velocities, and BJD TDB in days for the data. A signed Cn is the coefficient of cos(nθ), with θ increasing by 2π per orbit from the line-of-sight conjunction longitude of the M dwarf. Sn multiplies sin(nθ). All phases in tables are in orbital cycles. The optical and single-band WISE tables use ppm. The paired colour and surface coverage tables use fractions.

## Model inputs

* [Winters et al. (2020), §4.2.1 and Table 5](https://arxiv.org/pdf/2004.11225#page=7) give the projected rotational speed and a mass function of 0.06321 solar masses. [O’Brien et al. (2026), Table 3](https://arxiv.org/pdf/2607.11320#page=5) give 0.27 ± 0.01 solar masses, 0.29 ± 0.01 solar radii, 0.0080 ± 0.0002 solar luminosities and a temperature near 3,220 K for the M dwarf. We used those nominal values without fitting a light curve. The implied luminosity from the rounded radius and temperature differs slightly from the tabulated luminosity.
* The [photocentre solution](../photocentre/findings.md) supplies the white dwarf mass of 0.80356 solar masses and the associated [temperature, gravity and Gaia RP light fraction](../photocentre/atmosphere.csv). This relies on the ultraviolet constraints and a hydrogen atmosphere. The mass function sets sin i = [0.06321 (M + m)²]^(1/3)/M, where M is the white dwarf mass and m is the M-star mass. The separation is 1.9734 solar radii. Kepler's law then gives a projected M-star orbital speed of 125.32 km/s. For beaming and phasing we use 125.877 km/s, epoch 2458357.728374016 and period 0.3099280273679677 d from the [joint circular velocity fit](../epoch/fits.csv). Recomputing inclination at this speed gives 31.47° and changes the predicted TESS C2 by about 30 ppm.
* [Model manifest](models.csv) gives direct URLs and hashes for the [PHOENIX grid](https://phoenix.astro.physik.uni-goettingen.de/data/v3.0/SpecIntFITS/Z-0.0/), [TESS photon response](https://heasarc.gsfc.nasa.gov/docs/tess/data/tess-response-function-v2.0.csv), [WISE W2 response](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4h.html), [Gaia RP response](https://www.cosmos.esa.int/web/gaia/edr3-passbands), Gaia DR3 sampled XP spectrum of 1005873614080407296 and the [Montréal hydrogen atmosphere grid](https://www.astro.umontreal.ca/~bergeron/CoolingModels/). A fresh Gaia query can have a different ZIP wrapper. Model grids and stellar spectra are distinct data products.
* The TESS light curves for TIC 71038757 have [four SPOC URLs](../phase/archive.csv) and [one TESS-SPOC URL](../epoch/tess.csv) with SHA-256 checksums. The five sectors have 120 s or 200 s cadence. [Cryogenic WISE](../phase/wise.csv) and [NEOWISE](../phase/neowise.csv) are the [same IRSA extracts](../phase/findings.md) used earlier, with their recorded acceptance flags and control stars. Exposure epochs are already in BJD. No fit here selects or rephases individual visits.

## Integrating the two photospheres

[roche.py](roche.py) uses the centre of each star as origin, the companion at x = 1 and the spin axis along z. Positions are in units of the separation. For companion-to-star mass ratio q, the dimensionless positive potential, up to a constant, is

~~~text
Ω = 1/r + q (1/|r − x̂| − x − 1) + (1+q)(x² + y²)/2.
~~~

Solve for constant Ω with the volume of a sphere of the specified radius. Both stars are detached and convex on this grid. We then find the point associated with each outward normal and weight the solid angle in normal space by the inverse Gaussian curvature. The calculation checks the volume again by the divergence theorem. The primary spans 0.2874–0.2940 solar radii. Integrate each element over the phase arc for which its projected normal μ is positive. Reflection symmetry removes odd functions of azimuth from the shape integral. The companion sees the opposite aspect, reversing odd cosines. The [resolution grid](models_orbit.csv) changes the nominal TESS third harmonic by less than 1 ppm.

The thermal model uses local effective temperature proportional to gravity raised to 0.08, renormalized to give the input bolometric luminosity. This is a conventional convective-envelope assumption with [substantial limitations](https://arxiv.org/abs/1210.4004). Add the point-source companion flux onto the illuminated side including incidence angle and varying distance. The absorbed endpoint reradiates all incident energy locally and immediately. The alternative scatters the incident band flux with a Lambert law. Finite angular size of the illuminator, redistribution, spectral lines from an irradiated atmosphere and magnetic energy release are outside this model.

[passbands.py](passbands.py) integrates the solar-metallicity [Göttingen library](https://arxiv.org/abs/1303.5632) intensities over each photon response. Finite differences at 3,100 and 3,300 K and log g of 4.5 and 5.5 give the temperature and gravity slopes about 3,200 K, log g = 5. A linearized expansion in ln T and ln g is evaluated at each viewing angle. The weak white dwarf uses a linear limb law with coefficient 0.45 in TESS and 0.15 in W2, and a Planck approximation to its band derivative. Using the [Claret (2017) linear TESS coefficient](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A+A/600/A30) of 0.4973 for the M star (tableu, uLSM, q, PC, 3,200 K, log g = 5), plus a Planck temperature derivative, gives C2 = −3,358 ppm and C3 = −73 ppm. The [integrated intensities](intensity.csv.gz) and [passband derivatives](passbands.csv) are archived here.

### Doppler modulation

For Doppler factor D above unity on approach, the photon rate in a fixed filter R is proportional to

~~~text
D³ ∫ λ Fλ(λ) R(λ/D) dλ .
~~~

Use the centred fractional difference at the orbital speed. The two stars have opposite velocities. We anchor the optical slope to the measured Gaia XP spectrum. Its extension beyond 1,020 nm, fitted at 990–1,020 nm, contributes 2.8% of the TESS photons. Subtract a white dwarf Planck spectrum scaled to its predicted RP contribution. Its resulting TESS light fraction is 2.99%. Changing the extension from PHOENIX to Planck moves the M-star beaming coefficient from 7.66 to 7.59. A wholly synthetic M-star spectrum gives 6.53, a more important uncertainty. W2 uses PHOENIX, giving 0.985 instead of the blackbody value 1.57. The W2 white dwarf fraction of 0.305% uses its model absolute magnitude, parallax 61.2778 mas and the [adopted stellar W2 magnitude of 7.84](../phase/findings.md). The Göttingen intensity files end at 5.5 µm. For W2 the numerical Planck derivative changes by less than 0.001 compared with the analytic band average.

The eccentricity sensitivity adjusts longitude by 2h(cos θ − 1) + 2k sin θ and separation by the first-order inverse-distance increment k cos θ − h sin θ, with h = e cos ω and k = e sin ω from the [velocity variant](../epoch/findings.md). It rescales the dominant tide as inverse distance cubed and heating as inverse distance squared. This approximates a slowly adjusting equilibrium tide. No eccentric dynamic tide, finite propagation time between components, gravity response lag or rotational Doppler shift of individual patches is fitted.

## Measurements and coverage tests

[observe.py](observe.py) projects both data and harmonic basis through the same independent blockwise intercepts and slopes. It fits the signed coefficients in median-normalized flux, with exposure attenuation in the design matrix. SAP is divided by CROWDSAP after median normalization. The 4,096 block draws use one common [orbital clock realization](../epoch/rv.csv.gz) per draw, applying the corresponding rotation at each sector midpoint. The correction within a sector is treated as constant. Adding the expected C3 and S3 after normalization transmits both coefficients to numerical precision. This is a test of the linear analysis and clipping and cannot measure attenuation in the upstream satellite processing.

[infrared.py](infrared.py) combines duplicate scans by inverse variance. It applies the same design and weights to data and model. The uncertainty of a single visit includes the larger of unity and the reduced χ² as a covariance scale. Later visits have equal weights after their individual fits. The resampling unit is an entire visit, with a common clock draw. The early single-band table uses four for March and three for September, indicating the number of WISE bands in operation. [radius.py](radius.py) solves for the radius reproducing C2 while holding temperature, light fractions and the geometry of the chosen case fixed. The tabulated temperature at fixed luminosity is a separate consistency check.

The [cool-region calculation](spots.py) uses the [same specific intensity library at three lower temperatures](cool_models.csv). We multiply each M-star surface element by its angle-dependent cool-to-3,200 K intensity ratio. This neglects changes in the local gravity derivatives and magnetic opacity of cool patches. The resulting intercept and unnormalized harmonic coefficients are affine functions of the covered fractions. For a required coefficient a, impose N − a D = 0, where N and D are the harmonic and intercept. A linear program minimizes true surface area with each local fraction nonnegative and total coverage per element at most one. A separate fractional program minimizes the aligned optical signal. Areas and optical minima need not occur at the same map. TESS coefficients use a full-orbit quadrature. W2 uses the actual visit epochs and weights. These maps match selected harmonics only. They are allowed to change between seasons.

## Bounding the March colour

The specific intensities above do not reach 12 µm. We instead use the [STScI distribution of BT-Settl spectra](https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/phoenix-models-available-in-synphot) for **both** WISE bands here. [retrieve_ir.py](retrieve_ir.py) integrates photon counts from their wavelength and flux-density columns, with the [WISE response curves](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4h.html). [Inputs](ir_models.csv) and [integrated atmosphere ratios](ir_atmospheres.csv) are provided. At 2,600 K the ratios to the 3,200 K model are 0.605 and 0.684 in W2 and W3. At 3,600 K they are 1.241 and 1.192. The shorter wavelength is more sensitive to temperature in these models.

[The simultaneous reduction](colour.py) fits a constant, cosine and sine on exactly the same 12 scans in both bands, with equal weights. One duplicated scan is first averaged in both. The earlier W3 cut excluded scan 02777a with profile-fit χ² of 72.78. We held the quality cuts fixed and never moved the conjunction angle. Paired resampling keeps W2 and W3 together. Of 4,096 draws, 4,019 have at least six distinct scans and enter the [resampling scatter](paired_draws.csv.gz). Each draw includes its spectroscopic clock shift. The main bounds are evaluated on the original schedule. [field.py](field.py) independently recomputes them after each deletion and after removing a common field trend.

The nominal mesh has 2,304 surface cells. Each cell has any convex combination of the 2,600, 2,800, 3,000, 3,200, 3,300, 3,400, 3,500 and 3,600 K templates. The map is fixed throughout the visit, with arbitrary latitude and longitude and no constraint from the mean spectrum or bolometric luminosity. The local gravity and irradiation temperature factor multiplies each template temperature, using its band derivative on the grid. The white dwarf contributes constant light of 0.003 in units of an undistorted 3,200 K M star per band. The varying white dwarf contribution in the full model is much smaller than the effect tested here. The projected patch intensity uses the disk-normalized linear law

~~~text
I(μ) ∝ (1 − u + u μ) / (1 − u/3).
~~~

The [W2 coefficients](limb.csv) are the μ-weighted least-squares slopes of normalized Göttingen intensities, rounded to 0.237, 0.195, 0.167 and 0.151 at 2,600 through 3,200 K at 200 K steps. We hold the end values outside this interval. W3 uses an assumed u = 0.10. The deliberately extreme combined check adds 2,400, 3,700 and 3,800 K templates, 0.10 units of steady W2 light, and uses u = 0.10 − 0.20 × (3,200 − T)/600 in W3. Some cool regions then brighten toward the limb. These are sensitivity choices with no assigned probability.

### A bound valid for the entire grid of maps

Write Db and Nb for the fitted intercept and cosine coefficient in band b before normalization. The fitted signed fraction is ab = Nb/Db. Both D and N are sums of the contributions of each cell and linear in the chosen mixture. The minimum of D over all maps is positive in both bands. Given a2 ≤ q and any nonnegative λ,

~~~text
a3 ≤ [N3 − λ (N2 − q D2)] / D3.
~~~

An upper bound r is valid whenever the sum, over cells, of the largest local contribution to N3 − λ (N2 − q D2) − r D3 is nonpositive. This follows because the maximum of a linear function on a mixture occurs at one of its pure spectra. The code minimizes this upper bound numerically over λ. Its validity needs only the inequality at the returned λ. Independent linear programming on a coarser 576-cell mesh gives 0.048109226595 against an upper bound of 0.048109226598. The 2,304 and 5,184-cell upper bounds both round to 4.81%.

We can also drop the measured W2 amplitude entirely and keep just its positive sign. For the nominal grid, λ = 0.796342 satisfies D3 ≥ λ D2 for every map. If N2 ≥ 0,

~~~text
a3 − a2 ≤ (N3 − λ N2) / D3 ≤ 0.003928.
~~~

[certificate.csv](certificate.csv) gives the coefficients, positive lower bounds on the denominators and D3 − λ D2, and nonpositive maximum affine surplus in each case. [verify.py](verify.py) reconstructs these inequalities directly from the archived times and atmosphere ratios, without running the optimization or requiring any spectra. It also checks the conditional bounds at the measured W2 value. It allows 0.1 ppm for timestamp rounding. The [independent limb-law experiment](angular.py) permits every patch to choose its own W3 limb coefficient within a specified interval. At fixed disk flux the intensities for intermediate coefficients are convex combinations of the two endpoint profiles. A direct linear feasibility test checks both signed cosines together. It leaves all sine terms free.

## Running the checks

From the repository's tides directory run the following commands as needed.

~~~sh
python verify.py       # Published tables and bounds only, no network requests
python figure.py       # Rebuild the figure from the tables
python reproduce.py    # All archive requests, reductions, models and tests
~~~

[reproduce.py](reproduce.py) lists the exact run order. Fresh downloads and process caches stay under scratch. The TESS, WISE and spectroscopic inputs in sibling directories are read only. The full run uses Python with NumPy 2, SciPy, pandas, requests, Astropy and Matplotlib. The numerical tests include the solid angle intercepted by a sphere, conservation of stellar luminosity, zero shape modulation for pole-on viewing, and the Planck beaming identity. In the weak-distortion limit, the first three shape coefficients agree with the [Morris–Naftilan expansion as presented by Gomel et al., equations 1–2](https://arxiv.org/pdf/2008.11209#page=2) to within 0.15%. See [numerical diagnostics](numerics.csv). None of these implementation checks calibrates astrophysical model error.
