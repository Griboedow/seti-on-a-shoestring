# Does the drifting line toward HIP 13402 have distant copies?

**No counterpart of MLc1 met the prespecified tests.** The most striking matches were produced in a region full of slower-moving radio interference. The tests recovered related frequencies of known background lines, including two omitted by an earlier thresholded catalogue in the third observation. A separate, retrospective analysis finds a weak excess near the expected path when the telescope points 6.94° away. Its interpretation depends on the background model.

**The fixed and free searches had very different sensitivity.** For injected copies as strong as MLc1, the fixed test recovered 573 of 656. The global search with an unknown frequency offset recovered just 2 of 816. A later calibration by frequency block recovered 654 of 816, but it was chosen after seeing the interference. Weak copies remain possible.

The observation remains unlocalized. These results neither establish that MLc1 came from HIP 13402 nor identify a particular terrestrial emitter. They give no affirmative evidence of extraterrestrial technology.

## A test on previously unopened frequencies

[Ma et al. (2023)](https://seti.berkeley.edu/ml_gbt/MLSETI_NatAstron_arxiv3.pdf#page=7) reported the original candidate. Its [measured drift](../fastdrift/profiles.csv) changed from −1.400 to −0.839 to −1.090 Hz/s over three visits. We asked whether some other part of the spectrum repeated those changes, including when a moving interference carrier would reverse or alter the apparent motion.

We [fixed the predictions](design.md) before retrieving 17 new frequency blocks in each of the three target observations. Those blocks cover 50.55 MHz in total, distributed from 1141 to 1784 MHz. The full spectra were accessed via selected byte ranges. This test extends the [earlier search](../fastdrift/README.md) outside its original 2.97 MHz block. It uses additional frequencies in the same 2016 observations. The candidate itself, its profiles and the catalogue of threshold crossings were already known.

| Search | Scope | Result |
|---|---|---|
| [2017 catalogue](catalog_triples.csv) | 27,856 hits across three target visits | No three-hit counterpart with a drift scale above 0.564 times MLc1, even with generous tolerances |
| [Fixed forecasts](fixed.csv) | 41 electronic images, clock translations, moving sidebands and harmonic ratios | None passed. The best minimum score was 1.20, below the required 3 |
| [Unknown offset](validation.csv) | 13,333,389 grid positions across three transformations. The [first-two-visit selection](training.csv) froze 2,550 for visit 3 | The best three-visit minimum was 7.875. In 24.25% of alignment controls a search this large did at least as well, including the observed trial |
| [Known clock relatives](clock_fits.csv) | Five calibration paths excluded from candidate counts | Four stood out in the clipped filter. The fifth was so strong the filter flattened the line and both reference bands |

![Frequency coverage, prespecified forecasts, validation, shifted controls and injections](remote.png)

## Why the apparent matches do not establish a common source

The best fixed forecast was a shift of exactly 187.5 MHz, one receiver node bandwidth. Its scores were 1.20, 1.49 and 1.34. The common-translation rank was 357 of 240,450. Multiplying the rank fraction by 41 gives 0.0609, above the 0.025 allowance. A separate [receiver check](leakage.csv) found no corresponding strong copy of the broadband fluctuations. At this offset the residual pixel correlations were 0.00023–0.00028, within the variation at control displacements. This constrains a simple broadband duplication mechanism. A line-specific oscillator or mixing artifact could still be present.

The strongest free-offset result selected from the first two visits was at 1227.430500 MHz. Its first scores were 16.99 and 21.46. At the predicted third location the score fell to 0.24. The best surviving location by three-way minimum was near 1227.498313 MHz. Its scores were 7.875, 8.281 and 11.556. Both lie near the [nominal GPS L2 frequency](https://www.gps.gov/sites/default/files/2025-07/IS-GPS-200N.pdf#page=119), in a region with highly structured radio power.

![Measured spectral images for MLc1 and the strongest apparent matches](drifts.png)

The three-visit leader fails a direct [kinematic check](kinematics.csv). Allowing the center to move by up to 99 Hz gives local slopes of −0.42, −0.46 and −0.48 Hz/s. Those are close to a prominent family of narrow interference lines and far from the changing MLc1 profile. A wide matched filter can score highly when its prescribed track merely crosses a brighter signal.

A separate [background correlation](texture.csv) supports this interpretation. We masked catalogued features and compared fine-scale structure across visits. In the upper half of the 1227 MHz block, the first two visits correlate most at a displacement of −312 Hz. Reference clock A predicts −311 Hz. The correlation at the timing-adjusted clock prediction is 0.781. MLc1 predicts −675 Hz, with a correlation of −0.009. In visit 3 the pattern has weakened substantially. The peak is near −629 Hz, closer to clock A's −639 Hz than to MLc1's −1,354 Hz. The [correlation curves](texture_profiles.csv) and [nearest catalogue detections](nearest_free.csv) provide diagnostics. These are post-test checks, with no new detection claims.

## A check that the method can recover real interference

One reference line is near 1186.68 MHz. Scaling its frequency and drift by 153/116 and 155/116 predicts two other lines near 1565.19 and 1585.65 MHz. In the third visit the nearest [2017 catalogue entries](catalog_near.csv) are more than 2.27 kHz away. The untouched predictions nevertheless yield matched scores of 12.56 and 11.79. Fifteen and fourteen of sixteen integrations respectively show positive contrast. The [unclipped profiles](clock_profiles.csv) peak about 10 Hz above the predicted centers, a small but measurable systematic offset also visible in the earlier two visits. These two lines track the reference interference. Neither follows MLc1.

The bright control near 1207.14 MHz illustrates a failure mode. All 16 integrations of each visit have exactly flat filtered input within 19 channels on either side of the prediction after the common upper clip. Its near-zero matched score does not mean that the signal is absent. We retained this failed control and did not relax the clip for the science test.

## Could the same observations still hide copies?

Yes. The [injection test](sensitivity.csv) used real backgrounds and a Gaussian with the measured width and visit-dependent amplitude. The free-offset search pays a severe price for strong interference near 1227 MHz. In its [9,999 controls](null_maxima.csv), the 97.5th percentile of the largest three-visit minimum was 11.58. That can exceed the response from a genuine broad signal as weak as the third observation of MLc1.

| Injected peak relative to MLc1 | Fixed forecast | Free offset | Free offset with alternate block calibration |
|---|---:|---:|---:|
| 0% | 0.0% (0/656) | 0.0% (0/816) | 0.0% (0/816) |
| 25% | 7.2% (47/656) | 0.0% (0/816) | 5.6% (46/816) |
| 50% | 62.0% (407/656) | 0.0% (0/816) | 47.2% (385/816) |
| 100% | 87.3% (573/656) | 0.2% (2/816) | 80.1% (654/816) |

The last column is a [sensitivity diagnostic](block_sensitivity.csv) added after seeing this limitation. It compares with the strongest displaced track **within each block**, then multiplies the tail fractions by 17. It uses a fresh set of injection locations. No measured [block](block_controls.csv) passed this alternative either. The smallest adjusted fraction was 0.187. Restricting the free search's third-visit displacements to nearby frequencies gave [control tails](local_null.csv) of 0.968–0.980. The high primary score was particularly easy to reproduce in its own neighborhood.

An [amplitude test](modulation_summary.csv) checked whether the same time bins brightened in MLc1 and 637 recurrent catalogue lines. The largest absolute mean correlation was 0.400. Of 4,096 ways of cyclically displacing the three time series, 82.2% yielded an equal or larger maximum. Removing a linear trend gave 36.5%. The candidate's own timing profile was only weakly reproducible in [alternate frequency bins](modulation_split.csv), so this is a low-sensitivity check.

## The off-target hint

[The local analysis](nearby.md) used the measured 39.66 Hz median Gaussian width in the two intervening pointings. The first, toward HIP 12402, shows excess power near the forecast frequency in both halves. The second, toward HIP 12482, is weaker and less consistent with the forecast. Together they rank 2,998th among 1,047,449 common frequency shifts. This comparison uses published, previously examined pixels. If a control position can choose among the tested paths, backgrounds and individual or pooled scans, 5.71% reach the original pooled chord score. The result is suggestive of interference and falls short of a secure source identification.

## Reproduce the checks

See [methods, scope and commands](methods.md) for all input links, exclusions and assumptions. The public records include the [design](design.md), [training locations](training.csv) and [additional comparison plan](comparison.md). In this directory, `python verify.py` checks the reported tables without downloading spectra. Reproducing the measurement used about 2.69 GB of new bounded range requests, plus previously cached inputs. No whole telescope observation file was downloaded.
