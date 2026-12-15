# Reproduction and limits

The [frozen design](https://github.com/Griboedow/seti-on-a-shoestring/tree/f028e8d/encounters) specifies the only discovery contrast. Run from this directory using Python with NumPy, pandas, SciPy, requests, Astropy, PyArrow and Matplotlib. The independent sky tiling check also uses astropy-healpix. Raw files stay under scratch.

~~~sh
python sectors.py
python geometry_check.py
python infrared.py
python evaluate.py
python power.py
python balance.py
python vet.py
python figure.py
python audit.py
~~~

For an offline check, run only audit.py with pandas and NumPy. It reconstructs the exact test using integer combinations from pairs.csv. The outcome files have rounded physical estimates. The arm and red-tail flags preserve the original decisions.

## Selection

[Gaia DR4](https://arxiv.org/abs/2612.06191) supplies the six-dimensional states. The [ADQL selection](astrometry.py) uses a purely optical brightness proxy G − 1.6(BP−RP), astrometric quality, radial-velocity quality and Galactic latitude. The command sectors.py makes the same requests in source-ID ranges, subdividing after archive timeouts. Dense regions entirely within the excluded Galactic band are skipped. The centres of all NSIDE 256 subpixels of the 44 omitted nested NSIDE 8 cells reach only |b| = 13.68° or less, with more than a degree of margin. The optional geometry_check.py also compares the tree search to all pairs of the first 3,500 retained stars.

Subtract [tentative_parallax_bias](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) and invert the parallax at signal-to-noise above 100. Remove obvious non-dwarfs, astrometric blends, suspect or variable velocities where flagged, and offsets outside −0.50 to +0.75 mag about the optical main sequence. For [SPYGLASS-IV](https://arxiv.org/abs/2306.08150), veto matches within 1″ at epoch 2016.0 against all candidate members in [tables 1 and 4](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J%2FApJ%2F954%2F134), using generous catalogue limits G < 17 and distance < 210 pc. Also exclude stars with three or more other stars inside an ellipsoid with position and velocity scales 12 pc and 4 km/s. The [solar velocity](https://arxiv.org/abs/0912.3693) used for kinematic age matching is (11.1, 12.24, 7.25) km/s. Individual ages remain unknown.

## Geometry

The relative three-dimensional position **r** refers to the mean emission time of a pair seen in 2010.5. This accounts for differential light travel from the two stars. For relative velocity **v**, time to closest approach is −**r**·**v** / |**v**|². Negative means past. Propagate linearly over at most 150 kyr, neglecting the small differential Galactic tide. A nominal 0.35 pc miss is over 72,000 au. At that separation even four solar masses give an escape speed of only 0.31 km/s. A distant tidal impulse scale 2GMr/(b²v) for M = 2 solar masses, disk radius r = 100 au, b = 0.35 pc and v = 15 km/s is about 0.005 m/s. This order-of-magnitude argument concerns inner disks. Distant comet reservoirs and other [flyby effects](https://arxiv.org/abs/2207.09752) remain possible.

The uncertainty screen uses common antithetic Gaussian draws, parallax–proper motion covariances multiplied by 1.25², independent floors of 0.01 mas and 0.01 mas/yr, and a 0.5 km/s velocity floor in quadrature. These stress allowances have no posterior calibration. [Spatial systematics](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/sec_cu3ast_syst.html), unseen binaries and stellar line shifts are imperfectly modelled. Pairs enter a greedy disjoint matching ordered by a SHA-256 hash of the source IDs. No sign or infrared colour determines the ordering. The intercept speed in [balance.csv](balance.csv) is the launch speed required in the first star’s rest frame to reach the second at the reference time if departure was at closest approach. For closest separation b, relative speed v and elapsed time t, this is √(v² + b²/t²). It describes a scale for the past arm. It is not a fitted model of travel.

## Infrared and inference

Use the [ESA cross-match chain](https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_crossmatch/) and [AllWISE quality codes](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html). Exclude ambiguous associations, extended entries, artefact flags in either tested band and saturation-prone W2. The 256 neighbours per star may be shared across stars. Their local 95th percentile defines a relative red tail. The median defines the reported colour residual. Neither measures dust or technology in isolation.

The [exact test](design.py) treats passage signs as exchangeable within deterministic blocks built before using the signs or colours of the surviving pairs. It convolves the hypergeometric laws of post-passage successes in each block. This is an observational assumption. It can fail for a dissolving association or a spatially coherent calibration error. Other cuts and tests are diagnostics. The re-pairing check independently permutes the second components within each block and arm, retaining the observed marginal counts. For the sky check, replace both stars by unique field stars within 1.5° of the respective positions, each over 25 pc from the original in distance and the replacements over 20 pc apart in distance. Recompute the same field thresholds leaving the test star out.

For power, randomly reassign post labels within the fixed blocks, preserving the post counts. Brighten W3 alone in both components of random post pairs and repeat the same exact test. A random ordering of effective injections and a beta-binomial order statistic give the first detectable number of injections. This samples random subsets without refitting thresholds. It measures sensitivity conditional on two valid catalogue entries and cannot account for changes in inclusion, W2 emission or the duty cycle.

The illustrative blend check takes the three largest weaker-component residuals per arm, queries Gaia DR4 neighbours and [AllWISE profiles](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=II/328/allwise), and fits independent Gaussian image cores on [unWISE](https://arxiv.org/abs/1405.0308) W2 and W3 cutouts. These are reductions of related observations. The qph values include W4 quality in the last position, where U means an upper limit. The centroids are descriptive and noisy, particularly near the W3 detection limit. A clean optical field cannot exclude [background contamination](https://arxiv.org/abs/1207.0521).
