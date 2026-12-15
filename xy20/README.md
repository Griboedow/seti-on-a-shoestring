# What explains the March 2020 positions of 2013 XY20?

**The offset depends strongly on how the orbit is modelled.** Two positions taken at Maunakea on 24 March 2020 missed the JPL prediction by about 0.93″. A smooth force whose component perpendicular to the orbit varies with orbital phase predicted the same pair to 0.09″, with both points excluded from the fit. The uncertainty of that prediction is substantial. These data give no compelling evidence of a manoeuvre or technology.

This is a retrospective follow-up to the [small-body survey](../dynamics/findings.md). The object and anomalous date were already known before these models were tried. [Seligman et al. (2024), Tables 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11665882/) previously reported 2013 XY20 as a dark comet with a measurable out-of-plane acceleration.

![Four archival Mayall images of 2013 XY20 and a comparison of held-out orbital predictions](archive_test.png)

## What the archive added

A [CADC Solar System Object Image Search](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/ssois/apidoc.html) for 1 September 2013 through 14 December 2026 returned 1,439 product rows, including duplicate representations of exposures. We sampled four 30 s images of 2013 XY20 from the [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/). The [MANOS photometry paper by Thirouin et al.](https://doi.org/10.3847/1538-4365/aae1b0) already lists this January 2014 observing run. Its date is absent from the [79-position ESA record examined here](../dynamics/xy20_astrometry.csv). The new contribution here is a separate astrometric reduction of four of those exposures.

All four frames come from the Mayall 4 m telescope, Mosaic 1.1 at Kitt Peak, programme 2013B-0270, observers Moskovitz and Willman. The table gives measured minus JPL solution 25 in east (ΔRA × cos Dec) and north (ΔDec) arcseconds. The final column is the RMS error when withholding one reference star at a time, per axis.

| UTC midpoint, 3 Jan 2014 | FITS product | Gaia stars | East | North | Star RMS, E / N |
|---|---|---:|---:|---:|---:|
| 11:10:26 | [CCD 7, reduced](https://astroarchive.noirlab.edu/api/retrieve/c8cb5656307530103963dd507246afaa) | 35 | +0.277″ | −0.053″ | 0.048″ / 0.031″ |
| 11:13:18 | [CCD 7, reduced](https://astroarchive.noirlab.edu/api/retrieve/fa0a36837267f48c1a705ea550f2c62d) | 35 | +0.298″ | −0.046″ | 0.043″ / 0.026″ |
| 11:17:07 | [CCD 7, reduced](https://astroarchive.noirlab.edu/api/retrieve/f57d31079b0334834349a314a93bf95d) | 34 | +0.341″ | −0.029″ | 0.041″ / 0.028″ |
| 13:25:43 | [Raw amplifier 10](https://astroarchive.noirlab.edu/api/retrieve/296161aacabfa3f4ec3b45e1c0de5406) | 16 | +0.323″ | −0.053″ | 0.041″ / 0.032″ |

The first three are the first, fourth and eighth of eight matching reduced intensity products. A later raw frame was chosen to check another detector and pointing. It agrees within 0.021″ of the first three frames’ mean. The source moves about 270″ between the first and last images. We used the [Mayall coordinates](https://www-kpno.kpno.noirlab.edu/kpno-misc/mayall_params.html) in Horizons. The number 695 labels the Kitt Peak group in the tables.

[The plate measurements](measurements.csv) use elliptical Gaussian centroids. Changing to a Moffat profile shifts each result by less than 0.01″. The peak-to-local-noise ratios are 12–28. [Gaia DR3 stars](stars.csv) were propagated with proper motion and annual parallax. For the pipeline images we fitted an affine correction to the supplied sky coordinates. For the raw amplifier we matched star peaks to Gaia and fitted a local quadratic plate over 1,000 pixels. Using only stars within 800 pixels changes the raw result by 0.006″. A simple median offset using four or five nearby reference stars instead of an affine plane moves one reduced result by up to 0.09″.

**Treat Mayall as one night.** Its mean offset is (+0.310″, −0.045″). The headers describe approximate UTC. MJDSTART is 2.50–3.78 s later than MJD-OBS. [Time sensitivity](timing.csv) uses the recorded exposure midpoint, the alternative start keyword, and removal of the full along-track error. Relative to JPL, an arbitrary time correction still leaves 0.188–0.208″ across the direction of motion. The reference-star scatter leaves out common clock errors, trail asymmetry, colour-dependent refraction and other systematic errors. The test assigns 0.15″ per axis to this group as a working scale. It does not derive that scale from the stars.

## Which predictions survived?

Each model fits six state corrections. The steady model adds radial, transverse and orbit-normal accelerations (RTN) with constant coefficients A₁, A₂ and A₃, each scaled by inverse heliocentric distance squared. The drift model adds a linear trend in A₃ per 1,000 days. The phase model instead adds two projections of the heliocentric radial unit vector onto axes fixed in the reference orbital plane. This first harmonic allows a smooth seasonal variation, without fitting any impulse time. The normal-only model sets A₁ and A₂ to zero.

For the first two columns, each fit used only the **77 other ESA positions**. Both the T12 pair and all four Mayall measurements were withheld. For the remaining columns we omitted each of the 24 other station/UTC-date groups or 13 other stations in turn. All angular errors below are two-coordinate RMS in arcseconds, with equal weight per group in the summaries.

| Model | T12 pair | Mayall set | Mean over 24 groups | Median over 24 groups | Mean over 13 stations |
|---|---:|---:|---:|---:|---:|
| Gravity only | 0.411 | **0.234** | 0.683 | 0.561 | 0.841 |
| Normal only | 0.717 | 0.310 | 0.435 | 0.295 | 0.567 |
| Steady RTN | 0.930 | 0.373 | 0.455 | 0.258 | 0.592 |
| Normal drift | 0.239 | 0.282 | 0.350 | 0.258 | **0.449** |
| Orbital phase | **0.092** | 0.286 | 0.350 | 0.259 | 0.471 |

[All fits](fits.csv) · [Omitted groups](held_out.csv) · [Summary metrics](scores.csv) · [Prediction covariances and scores](forecast.csv)

- Adding T12 to the steady fit improves the withheld Mayall RMS from 0.373″ to 0.250″. With the phase terms, the same change is only 0.286″ to 0.284″. Mayall alone favours gravity and cannot select a specific mechanism. The much broader set of omitted groups disfavours gravity.
- Adding Mayall while still withholding T12 yields 0.892″ for steady RTN, 0.256″ for drift and 0.048″ for phase. The phase model's nominal orbit-only forecast uncertainties from the 77-point fit are 0.407″ east and 0.562″ north. Omitting station 291 as well makes its T12 RMS **1.092″**. The 0.092″ agreement is sensitive to which measurements are available.
- Drift improves on steady RTN for 18 of 24 groups and 10 of 13 stations. Phase improves on it for 17 of 24 groups and 10 of 13 stations. The medians for the three models are almost identical. Their mean Gaussian log scores on the 24 group centroids, higher being better, are −0.755 for drift, −0.808 for phase and −0.955 for steady RTN. These use the formal forecast covariance plus the assumed group measurement uncertainty. They depend on the weights and share training data. They are unsuitable as evidence ratios for an artificial origin.

The baseline is [JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html) solution 25, which used 76 observations through 24 January 2020. ESA lists 77 prior to March, so the 77-point refit does not duplicate JPL's choices. The two March measurements were already available when solution 25 was calculated. We do not know why JPL excluded them. The reference trajectory can retain information about omitted observations. Independent remeasurement of an old night and retrospective prediction have different evidential weight from a new observing campaign.

The [differential orbit model](design.py) uses the reference epoch JD 2457720.5 TDB and daily heliocentric vectors for the target, Mercury, Venus, Earth, Moon, Mars, Jupiter and Saturn. It integrates gravity gradients including the Sun with [JPL gravitational parameters](https://ssd.jpl.nasa.gov/astro_par.html), converts UTC reception to TDB emission time and applies a differential light-time correction. It omits relativistic and minor-perturber **gradients** around the existing JPL trajectory. A [nonlinear propagation of fitted offsets](nonlinear.csv) changed evaluated positions by at most 0.0033″. This checks linearisation within the adopted force model.

The fit weights each coordinate by inverse ESA variance divided by the number of measurements at that station on that UTC date. The results include an individual-weight sensitivity check. Sample names are `other` for the 77 earlier catalogue positions, `T12` for 24 March and `Mayall` for our reductions. In the output, `catalog` includes T12 and `complete` includes all 83. State corrections use km and km/day. Force coefficients are in 10⁻¹¹ au/day². Formal and cluster-based standard errors are conditional diagnostics. Zero coefficients outside a model's fitted columns are fixed.

## Did the T12 clock run late?

[MPC 2020-F182](https://minorplanetcenter.net/mpec/K20/K20FI2.html) records the two XY20 midpoints. The [MPC ADES entries](../dynamics/raw/2013XY20_ades.json) report 960 s integrations, 29 Gaia DR2 reference stars each, and 1.4″ and 1.3″ seeing. The tracklet ID is 00000EhaPG. [T12](https://sbnmpc.astro.umd.edu/mpecwatch/byStation/station_T12.html) is the University of Hawaiʻi 88-inch telescope on Maunakea. [MPC 2020-F126](https://minorplanetcenter.net/mpec/K20/K20FC6.html) and [2020-F132](https://minorplanetcenter.net/mpec/K20/K20FD2.html) name the UH/Tholen NEO follow-up programme, observer D. Hung and measurer D. J. Tholen for other objects there that night. The XY20 records do not separately name the operator or proposal. We found no public originals for the two T12 exposures in SSOIS or on the [telescope site](https://legacy.ifa.hawaii.edu/88inch/).

A particularly fast control object, **2020 FJ4**, was measured at T12 at 09:56:43 and 09:57:23 UTC, between the two recorded XY20 integrations. A common 29 s shift, suggested by the XY20 along-track residuals, would displace FJ4 by 11.18″ and 11.19″. We fitted six state corrections around Horizons solution 3 with all five T12 points excluded from the [ESA FJ4 data](https://neo.ssa.esa.int/PSDB-portlet/download?file=2020FJ4.rwo).

The [63 measurements from 10 other stations](fj4_positions.csv) predict the two intervening FJ4 positions to 0.277″ and 0.254″. Across four weighting and rejection schemes the largest miss is 0.505″. This strongly disfavours a shared 29 s observatory clock error. A timing error specific to the long XY20 integrations, miscentring or other reduction issues remain possible. The FJ4 fit also uses a full-arc JPL reference. [All control results](clock_control.csv) include both the nominal and shifted residuals.

## Rejected leads and limits

- A [70 s DECam image](https://astroarchive.noirlab.edu/api/retrieve/bad5398e9c4dfadfe2015d5fdc5f4e97) from 16 September 2019, programme 2019B-0910, gave only [1.46 local robust scatter units](decam.csv) at the predicted position after a 2.8-pixel Gaussian filter. The surrounding pixel values are correlated. No position from that image enters the fit.
- Of [14 Pan-STARRS1 warp cutouts](ps1_screen.csv), six lacked a valid central pixel. The strongest apparent match on 17 November 2013 coincides within 0.15″ with Gaia DR3 3317512939358553216, versus 1.36″ from XY20. The remaining weak or edge-affected matches and same-night catalogue overlaps supply no clean independent epoch here. See [MAST warp coverage](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812337/PS1%2BWarp%2BImages) and the [time convention](https://outerspace.stsci.edu/pages/viewpage.action?pageId=442401391).
- We have **no independent observation after March 2020** in this analysis. The four Mayall frames help test the orbit six years earlier. The extra force terms illustrate model ambiguity. They do not measure a specific outgassing law, establish a sustained trend, or demonstrate control. A calibrated observation at another apparition, reported before refitting, would be more decisive.

## Reproduce

From this directory use Python 3.14 with [the pinned dependencies](../requirements.txt). For a fast offline rerun, the two position tables and their corresponding design matrices are included. Each position maps to two consecutive matrix rows, east then north. The audit also checks the saved plate and nonlinear results.

~~~sh
python -B compare.py
python -B clock.py
python -B audit.py
~~~

For a full rebuild from public sources, run these commands in order. Downloads total about 540 MB. The archive images and query caches live in the ignored `scratch/` directory. [The exposure manifest](images.csv) records the NOIRLab URLs, MD5 values, FITS extensions and ephemerides. The [PS1 manifest](ps1_images.csv) gives MAST warp paths. Both manifests are supplied so a changed archive index need not block image access.

~~~sh
python -B sources.py
python -B plates.py
python -B ps1.py --refresh
python -B design.py
python -B compare.py
python -B clock.py --refresh
python -B check.py
python -B figure.py
python -B audit.py
~~~

The main trajectory script reads [the companion astrometry](../dynamics/xy20_astrometry.csv) and uses the companion Horizons responses if available. Regenerating trajectories requires the cited JPL solution versions. If the live orbit changes, the scripts stop to avoid mixing reference solutions. The offline fits still work. Running `plates.py` and `ps1.py` without regenerating the manifests uses the saved exposure choices.

The images come from NSF NOIRLab's Astro Data Archive, with observations at Kitt Peak National Observatory and Cerro Tololo Inter-American Observatory. We acknowledge the Tohono O’odham Nation, on whose land Kitt Peak is located. Stellar positions use [ESA Gaia](https://www.cosmos.esa.int/web/gaia/data-release-3) data processed by the Gaia Data Processing and Analysis Consortium, obtained from the [Gaia Archive](https://gea.esac.esa.int/archive/). The [ESA NEOCC optical records](https://neo.ssa.esa.int/PSDB-portlet/download?file=2013XY20.rwo), Minor Planet Center and NASA/JPL data underpin the orbit comparisons. The archive and calculation date was 15 December 2026 UTC.
