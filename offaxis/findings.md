# Flashes beside the star

**Two apparent four-channel repeaters are consistent with accidental matches.** In a search of the pixels left out of Kepler light curves we found nearly the same number of repeaters when we substituted other sky fields. The brighter case also failed a prediction for the light falling inside the stellar aperture. Neither repeated on all four channels in either later set. One further image matched near Kepler-491.

## A small blind survey

Use the area around stars that happens to be read out by the detector. A compact flash could have no bright catalog counterpart, be completely removed as a particle hit and have no known clock. Its predicted signature is a repeatable position and roughly equal fluence after the telescope rolls. We searched 6–24 arcsec from each target. Most of the annulus lies outside these small stamps. [Prior work and rules](plan.md)

We used 419 of 420 quarter files across 56 Kepler fields. One short series lacked enough exposures. The unused pixels contribute about 16.5 square degree hours before any image, edge or radial cuts. The [first two rolls](early_coverage.csv) yielded 5,009 compact positive images in 676,255 usable exposures. The [other two](late_coverage.csv) gave 5,039 in 701,422. **9,396 of 10,048** images would have missed the initial two-pixel trigger without restoring removed charge. There were no accepted negative images. Particles add positive charge, so reversing sign cannot estimate their contamination rate.

In the first two rolls, 761 pairs met the separation and fluence cuts. We forecast the [strongest pair per field](forecast.csv) for 52 fields. Seven got a match on the third roll and 13 on the fourth. Only **two** matched on both. These are sky locations near the target names, with no established physical association.

| Target field | Offset east, north | Predicted electrons/s averaged over one exposure | Channels with matches |
|---|---|---:|---|
| Kepler-7 | +10.11″, −3.48″ | 182.4 | 17, 57, 65, 25 |
| Kepler-491 | +1.00″, −13.92″ | 53.7 | 39, 63, 47, 23 |

* Of 50 fields with all four rolls represented, 49 had forecasts. [Swapping the later fields](swaps.csv) within two aperture-size groups gave 1.87 matches on average. Counting ties and the original pairing, 57.53% of assignments gave at least two. The swap assumes only approximate comparability within groups. It is an accidental-alignment diagnostic.
* Our detector control returned the same two [matches](validation.csv). We learned that the focal plane has [fourfold symmetry](followup.md). The direction of increasing image column on the sky spans only 0.10° across the four Kepler-7 images and 0.02° or less at Kepler-491. This control cannot separate the effects.
* The [raw counts](raw.csv) show real charge excesses. The candidate times in the Kepler-7 field had no other accepted off-axis event in the sample. In the Kepler-491 field, two of the four times had two other events, including one on the same channel at cadence 8453. No timing veto was imposed.

## The withheld pixels

![Four images near Kepler-7 with the expected and measured spill into the stellar aperture](spill.png)

We fit a single sky position and flux to the four exterior images. A point source should spill some light inside the aperture. These pixels were not used to find the pairs. The [image check](joint.csv) gives a predicted projection of 20.60 nominal noise scales at Kepler-7 but only 1.85 measured. A narrower core predicts 15.04 with 1.39 measured. Even four independent fluxes do not fix the missing light. [Individual pixels](pixels.csv)

We added simulated sources to the same fields at random other times, using the fitted parameters, pointing shifts and actual noise. For the primary profile, only 3 of 2,048 [new fits](goodness.csv) missed the spill by at least as much. These trials do not include initial pair selection. The joint exterior fit is also poor, with a squared residual sum of 1,408 over 84 pixels against a simulated median of 97. Heavy tails are visible in real backgrounds. These numbers cannot be read as Gaussian significances.

At Kepler-491 the expected spill was only 0.16 and the measurement 0.62. Its exterior residual was exceeded in 252/2,048 simulations. The withheld pixels have essentially no power here. Nearby particle hits, an unknown optical response, other stars and an intermittent source remain possibilities.

## How often does a real point survive?

We injected one pulse per roll at each of 6,400 positions uniform in area across the search annuli of the 50 four-roll fields. These [trials](trials.csv.gz) include reference noise and real competitors. A pulse was added entirely to the restored charge. The total fluxes refer to the full footprint before the aperture cuts.

| Profile | At 25 electrons/s | At 100 | At 400 |
|---|---:|---:|---:|
| Round | 0 | 203 | 607 |
| Elongated | 0 | 180 | 556 |
| One pixel or three-pixel straight track | 0 | 0 | 0 |

Only 435 of 6,400 round placements landed at least 55% of the light in the unused pixels on all four rolls. Some less complete footprints fit at inward-shifted positions and therefore pass. The table counts the exact early pair winning and both later events matching. [Stage counts](recovery.csv) include these intermediate losses. Simple tracks are poor proxies for the diversity of real particle deposits.

At the two **actual forecast locations**, keeping the original winners as competitors suppressed even copies of the signal. Only 125 of 8,192 round trials won all four rolls at Kepler-7 and none did at Kepler-491. None of the 125 had as large an aperture discrepancy. [Model variants](conditional.csv) · [Reason for repeating without the original winners](replacement.md)

Removing just the original winners from the competition changed the [round-source recovery](replacement.csv) to **5,742/8,192** at Kepler-7 and **167/8,192** at Kepler-491 for the original predictions. Shifting to the best exterior positions gave 6,772 and 1,156. None of the 5,742 selected sources at the Kepler-7 forecast missed the aperture by as much as the real event. At Kepler-491, 120 of 167 did. A high discovery score can make a new injection look much less detectable than it would have been at discovery.

## More observations

The [unchanged predictions](continuation.md) were frozen before retrieving Q10–17. The first eight [later files](return_files.csv) covered Q10–13 on both fields. None of their [189 accepted images](return_images.csv) matched both position and fluence. Adding a round flash on one random usable exposure per roll gave **1,907/2,048** passes on all four at Kepler-7. No trial missed every roll there. At Kepler-491, only **44/2,048** passed on all four but just **7/2,048** missed every roll. Zero hits therefore challenge this specific schedule more than failure of the four-hit threshold alone. The count of complete misses is descriptive. These injections assume exactly one well-placed pulse per roll. Gaps, variability and other profiles can change the conclusion. [Later counts](return_summary.csv)

The final eight [files](extra_files.csv), Q14–17, gave **one match among 143 images**, in Q15 near Kepler-491 at cadence 66559. It lay 1.17″ from the forecast with 43.0 against 53.7 electrons/s. No other roll matched. At Kepler-7 the Q16 geometry alone prevented all 2,048 artificial four-roll recoveries. At Kepler-491, 28 passed all four and six missed all four. The same seed couples the two simulated four-quarter sets. [Images](extra_images.csv) · [Counts](extra_summary.csv)

## Was the fifth image light?

We repeated the fit with the [mission's calibration](prf_plan.md) for all eight channels, leaving the fifth image entirely out of the fit. The four exterior images determined the position and the fluence. The [median stars](prf_stars.csv) fit to within 0.9–3.1% of their pixel-vector norm with shifts below 0.08 pixel. We interpolated the three enclosing responses from five tabulated positions and normalized over the full model footprint. [Fitted models](prf_fit.csv) · [Raw counts and differences](prf_pixels.csv)

| Test | Observed | Simulated median | At least as extreme out of 2,048 |
|---|---:|---:|---:|
| Kepler-7 exterior squared residual | 852 | 97 | 73 |
| Kepler-7 absolute spill error | 16.68 | 0.77 | 3 |
| Kepler-491 exterior squared residual | 134 | 80 | 300 |
| Kepler-491 absolute spill error | 0.54 | 0.73 | 1,290 |
| Kepler-491 full fifth-image squared residual | 59.48 | 20.16 | 159 |

At Kepler-7 the expected aperture projection remained large (18.19 versus 1.51 measured). Neither calibrating the shift on the target nor fitting separate fluences fixed it. At Kepler-491 the fifth image has real extra raw charge, but much of it is confined to the edge column. At the corner the prediction was 21.38 electrons/s and the measurement 15.59. Two rows farther along the same column, 0.13 was predicted and 3.91 measured. Particle tracks remain plausible. The fifth image is compatible with some [simulated point sources](prf_trials.csv.gz) on real backgrounds. It was selected on a loose match, and these simulations omit the discovery and recurrence cuts. The table gives diagnostic ranks without a claim of significance.

## Reproduction

In the [project environment](../requirements.txt), `python verify.py` checks the saved catalogs without a download. For raw data run `python camera.py --restore`, `python repeat.py`, then both with `--late`. Run `python inject.py`, `python joint.py`, `python bootstrap.py`, `python selected.py`, `python replacement.py` and `python plot.py` for the simulations and figures. The later sky test uses `python revisit.py --restore`. Repeat with `--extra` for Q14–17. Run `python calibration.py`, `python calibrated.py` and `python recheck.py` for the calibrated comparison. Omit `--restore` with the original stamps already in `../dropped/scratch/`.
