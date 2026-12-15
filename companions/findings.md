# Does an unseen companion explain the infrared excess?

**C48 showed repeatable motion of its centre of light at about 130 days.** A pattern in Gaia's scanning can mimic that period. The independent velocity prediction failed, and injections show the spectra were too weak to settle the question. We found no population excess of companions and no evidence of engineering.

![C48 held-out astrometry agrees with the prediction. The held-out spectrum fits a static model better.](c48.png)

## What repeated at C48

Gaia DR4 **2095551965773599360** (AllWISE J183027.87+355351.9) has single-star RUWE 1.123 and no published non-single-star solution in our search. Our [fixed search](epoch_plan.md) used 64 visits in 37 time groups to predict a 129.77-day oscillation. In [30 held-out visits](c48_validation.csv) the fitted scale was 0.957. The prediction reduced squared error by 51%. The phase rank was 0.00015 against a threshold of 0.05/62. Of [117 tested stars](epochs.csv), only C48, a comparison star with a published orbit and [Gaia BH1](https://arxiv.org/abs/2209.06833) passed. This rank assumes exchangeable phases and does not account for a persistent scanning artefact.

* The same peak returned when [rotating the held-out groups](refolds.csv). Restricting to Gaia-accepted samples gave a rank of 0.00035. Subtracting the median residual of [11–24 nearby stars per visit](common.csv) left a 0.221 mas oscillation. Training only on the last half instead selected a failed 417-day prediction in a [chronological check](block_checks.csv).
* A combination of the nominal [scanning frequencies](https://arxiv.org/abs/2212.11971), 5.8 minus 3 cycles per year, gives 130.45 days. It differs by [0.09 cycles](alias.csv) over the data. Adding scan harmonics, focal-plane and rate terms removes 61% of the projected signal power and [moves the largest peak](sign_tests.csv) to 121.46 days. This neither demonstrates an alias nor resolves the ambiguity.
* A circular [fit with a colour term](c48_fits.csv) gives 0.237 mas. At 1.066 mas parallax with a 0.786 solar-mass primary, a dark secondary would weigh **0.53 solar masses**. A [simple dwarf sequence comparison](mass_check.csv) reaches 0.197 mas for a single ordinary secondary and 0.297 mas for an equal-mass pair. The extended nuisance fit drops the measured amplitude to 0.185 mas. A compact object cannot be inferred. Even mean versus median reductions change the predicted velocity semiamplitude from 11.51 to 5.79 km/s.

## A separate test with the spectra

We [fixed two possible signs](rvs_plan.md), then used early Gaia spectra to choose the sign, velocity zero point and spectral contrast. The [signed velocities](rvs_frozen.csv) were published before reading the validation pixels. The two targets have [very weak epoch spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_flags.html). We compared a shifting absorption template to a static one across visits.

| Source | Usable test spectra | Predicted range, km/s | Gain over static | Phase rank | Best velocity multiplier |
|---|---:|---:|---:|---:|---:|
| C48 | 20 | −5.11 to +6.36 | −0.71 | 0.531 | 0.50 |
| C23 | 19 | −32.33 to −12.54 | +5.94 | 0.227 | 2.25 |
| Gaia BH1 | 10 | +11.64 to +69.42 | +73.43 | 0.00005 | 1.15 |
| HD 202410 A | 4 | −6.27 to +4.79 | −162.33 | 0.871 | 0.00 |

Only BH1 [passed](rvs_validation.csv). At nominal amplitude, [injected spectra](rvs_sensitivity.csv) recovered the correct sign **and** met every cut in 1/150 trials for each C48 model and 4/150 for C23. Three of 450 static injections passed. For C48 the first useful external test would be repeated stellar velocities precise to about 1 km/s across several months.

## The catalogue comparison

All 62 [infrared targets](targets.csv), 212 [matched controls](balance.csv) and two positive controls matched uniquely within 1.7 mas. We checked the [NSS tables directly](solutions.csv) because [some flags omit solutions](https://www.cosmos.esa.int/web/gaia/dr4-known-issues). The [two prespecified tests](protocol.md) for the 53 [Contardo & Hogg stars](https://arxiv.org/abs/2403.18941) gave the following [conditional upper tails](tests.csv).

| Indicator | Infrared targets | Matched controls | p |
|---|---:|---:|---:|
| Wide candidate | 0/52 | 1/204 | 1.000 |
| RUWE ≥ 1.4 or astrometric model | 3/53 | 10/212 | 0.511 |

C43 lacked main-catalogue kinematics, losing one stratum. Four other controls lacked them too. [Using direct acceleration solutions](alternate_centres.csv) added no matches. Four offset searches per eligible star found none. The median angular coverage spans only 31% of the 1,000–20,000 au interval in log separation. [Conditional recovery](wide_injections.csv) across that interval averaged 33% at G = 18 and 9% at G = 20. At 0.3 mas, [epoch injections](recovery.csv) recovered 22–31% across three periods.

## Individual checks

* **C23** has a 268.59 ± 1.65 day DR4 orbit. The blind fit selected 267.68 days but failed validation. One extreme visit had only one of nine samples accepted by Gaia. Using accepted samples [recovers the published motion](direct_check.csv), scale 1.019 ± 0.056, on the same Gaia data. **C43** has measurable curvature, while **C36** has RUWE 1.891 without a fitted NSS orbit.
* **C34** has a [secondary catalogue entry](extra_details.csv) 0.306″ southwest, with 15 matched visits but no calibrated G measurement or parallax. It does not explain the eastward unWISE offset. The [joint W3 prediction](position_plan.md) for C23, C34 and C43 failed, with [ranks 0.051 and 0.185](joint.csv). C23 shifted west as expected but also farther south. The nearby [RACS radio detection](racs.csv) has positional errors of 2.6–2.8″.
* **HD 202410 A and B** match at 44.39″, about 2,903 au, with a transverse velocity difference of 0.137 km/s. B has RUWE 1.011. A's nominal 10.297-day DR4 orbit predicts a 12.65 km/s span across [11 valid velocities](hd_rv.csv). The measured span is 0.73 km/s. The [fitted semiamplitude](hd_check.csv) is 0.011 ± 0.164 km/s against 6.59 predicted. A nearly face-on geometry remains possible. The [short-period solution](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_qa.html) cannot be B or locate [B's excess](../secondary/findings.md).
* The [Torlakcik star](../lowmass/README.md) differs in parallax from its 6.09″ neighbour by 5.64 mas. [Hephaistos A–G](https://arxiv.org/pdf/2405.02927#page=9) have RUWE 0.968–1.042 and no direct NSS solutions. F and G have very sparse extra detections, at most three astrometric visits. Clean Gaia fits cannot exclude contamination. [JWST resolved galaxies at D and E](https://arxiv.org/abs/2607.09460), [VLBI identified a radio galaxy near G](https://arxiv.org/abs/2501.05152), and [archival evidence](https://arxiv.org/abs/2607.03619) implicates additional fields.

[Reproduction, sources and limitations](methods.md)
