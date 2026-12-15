# Reproduce the companion checks

Run in this directory with Python, NumPy, pandas, SciPy, requests, Astropy, PyArrow and Matplotlib. The tested versions were Python 3.14, NumPy 2.4, pandas 3.1, SciPy 1.18, requests 2.32, Astropy 8.0 and PyArrow 26. The selective Parquet reader in [scanpairs/bulk](../scanpairs/bulk/retrieve.py) must be present. All raw queries and images are cached under the ignored scratch directory. The small public tables suffice for the final consistency check.

~~~sh
python controls.py
python crossmatch.py
python models.py
python wide.py
python fields.py
python detail.py
python tests.py
python retrieve_epochs.py
python epochs.py
python sensitivity.py
python hd.py
python cadence.py
python orbit.py
python aliases.py
python physical.py
python blend.py
python predict.py
python images.py
python centres.py
python predict_rvs.py
python spectra_data.py --train
python train.py
python validate.py
python rvs_power.py
python figure.py
python audit.py
~~~

Retry a failed download by rerunning that stage. Check [epoch_inputs.csv](epoch_inputs.csv) for absent sources before proceeding. All 117 astrometric series used here were obtained. DataLink may package whole time series. [spectra_data.py](spectra_data.py) uses the frozen transit IDs to select a partition before reading any flux arrays. Metadata, raw file dates and archive ordering may change. The signal tests use numeric data sorted by visit time.

## Inputs and checks

* [Gaia Archive](https://gea.esac.esa.int/archive/) supplies the DR3 selection, DR4 cross-reference, catalogues and [epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html). [The ESA bulk release](https://cdn.gea.esac.esa.int/?prefix=Gaia/gdr4/) supplies indexed subsets. We also queried both sides of resolved pairs, [source environments](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_source_environment/ssec_dm_gaia_source_environment.html) and all-source entries. Optical morphology flags do not measure infrared confusion. Published infrared selection differs from the control cuts, particularly in isolation. DR4 reprocesses and extends DR3.
* [The main plan](https://github.com/Griboedow/seti-on-a-shoestring/blob/289a25b/companions/protocol.md) and [the visit search](https://github.com/Griboedow/seti-on-a-shoestring/blob/bd29561/companions/epoch_plan.md) preceded the corresponding measurements. A scalar parallax factor and the sine and cosine of scan angle project position, motion and parallax. TCB days use J2017.5 as reference. Validation removes its own nuisance terms from both the data and the fixed prediction. The additional AGIS, chronological, nearby-star and scan-harmonic checks are exploratory. [Scanning artefacts](https://arxiv.org/abs/2212.11971) can survive group sign flips. The C48 bootstrap resamples whole time groups close to the selected frequency. It omits competing periods and is biased towards larger major axes for near-circular projections.
* Wide injections draw log-uniform projected separations, use the sky-plane circular speed for 1.5 solar masses with random direction, and sample catalogue errors and failed quality flags from the local fields in 1-mag intervals. They omit companions missing from Gaia entirely. The binary-motion injections use random phases and isotropic poles on all 53 first-control curves. Recovery requires the validation cut and a frequency within one cycle over the baseline.
* For [NSS orbits](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html), the dark mass solves (a_ph/parallax)³/P² = M₂³/(M₁+M₂)² in au, years and solar masses. With light, multiply the relative semimajor axis by the absolute difference between secondary mass and light fractions. The [mass-ratio method](https://arxiv.org/abs/1905.08542) motivates our comparison with the [Mamajek dwarf sequence](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt) at fixed total G, approximating the secondary with one or two dwarfs. This is a scale estimate, without a joint stellar-evolution fit. The [HD 202410 A check](hd.py) uses the published NSS covariance and [RVS epochs](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html). At fixed orbital shape the 95% bound is 0.333 km/s, requiring within 1.97° of face-on at the catalogue axis. Relaxing the geometry weakens the bound. Covariance draws are diagnostic only.
* [The W3 prediction](https://github.com/Griboedow/seti-on-a-shoestring/blob/13f886a/companions/position_plan.md) used [published photospheric estimates](https://github.com/contardog/NotATechnosignatureSearch/blob/fc257c9c3fd54f4edb7e94d61cc5b9a20b27bc2b/53candidates_allcol.csv), [unWISE](https://catalog.unwise.me/) and [AllWISE Atlas images](https://irsa.ipac.caltech.edu/Missions/wise.html). [RACS DR1](https://arxiv.org/abs/2109.00956) provides radio context. The 10″ Gaussian fits over-recovered inserted shifts by 24–32% in the three primary fields. The 12″ check also failed. All five additional fields are descriptive.
* [The spectroscopic plan](https://github.com/Griboedow/seti-on-a-shoestring/blob/1fdf8fd/companions/rvs_plan.md) and [the signed predictions](https://github.com/Griboedow/seti-on-a-shoestring/blob/eefd45e/companions/rvs_frozen.csv) define two stages. The score is a decrease in squared, robustly normalized residuals. The catalogue mean velocity constrains a shared search range, so only the changing phase is tested independently. [The actual score](validate.py) uses direct wavelength interpolation. [Simulations](rvs_power.py) use 0.1 km/s score interpolation, unit contrast, 150 rolls per case and 999 control shifts. At twice nominal amplitude the fixed 0.5–1.5 scale cut can reject a strong injected signal. Never interpret these low recoveries as a population limit.
