# Eleven minutes from recurrence on Kepler-718

**Follow-up.** The [other-channel test](extended.md) found no repeat in 202 later orbital windows at Kepler-718. The image comparisons below address the original pair.

**Two apparent flashes missed 26 orbital periods by only 11.71 minutes. Their images weaken a stellar interpretation.** The two occurred on the same detector, in the same quarter. They do not satisfy the requirement for a repeat on other channels. Kepler-718 b has a 2.05235 d period. Each Kepler measurement integrates about 29.4 minutes.

![Two restored images at Kepler-718, the expected stellar pattern and residuals. The black box marks an excess outside the second aperture.](pair.png)

## How unusual is the timing?

The [second checkpoint](batches.md) added 444,338 outside-transit measurements and four hits on three stars. With the [first checkpoint](findings.md), that gives **eight hits on six stars in 1,033,581 exposures**. No central hit was seen in 5,817 mid-transit samples. The two stars with two hits are Kepler-636 and Kepler-718. The Kepler-636 phases differed markedly. At Kepler-718 the two phases were 0.238114 and 0.234153. The [fixed prediction](second_forecast.csv) uses the stronger image at 0.238114.

Given that two qualifying images fell in Q6 at Kepler-718, nine of 1,225 possible pairs of eligible, particle-flagged times agreed within the observed tolerance. Sixteen of 14,406 pairs did at the other two-hit star in its own two quarters. The conditional chance of at least one match is **0.84%** if the flagged times are exchangeable and the two stars independent. Using all admissible times gives 0.96%. At the original 1.5-cadence tolerance these become 3.74% and 3.72%. The tighter cutoff was chosen from the data. These ranks do not account for other searches, the choice of checkpoint or systematic changes in image selection. [Pair design](doublet.md) · [Enumeration](pairs.csv)

## Was the same source responsible?

Raw counts within the aperture rose by 9.30 and 7.93 local noise scales respectively. None of the four and three usable comparison stars on channel 29 had the same flag at the respective times. This checks only a small portion of the detector.

* **Cadence 21488.** Two adjacent pixels in one column contained almost all the light. The next column should have picked up 4.9 and 6.5 electrons/s on two pixels. It received 0.3 and 2.0. Only 5 of 3,473 selected artificial stellar images on the same quarter had as large an aperture residual.
* **Cadence 24099.** The five aperture pixels fit better. An extra pixel at (2, 3) had **10.29 electrons/s against 0.73** predicted, including 8.83 removed by the pipeline. This raised the largest absolute exterior residual to 7.18 scales using the full quarter for noise, or 6.81 using the local interval in the plot. Of 2,115 selected stellar trials, 67 gave at least as large an exterior error. The all-pixel error was exceeded in 78. Stellar trials preserve the locations of correction and add a real star's pattern. The two alternate ways of splitting the charge gave the same counts. [Trial counts](star_trials.csv) · [Pixel data](second_pixels.csv)

We also took **18,387** measured 3 × 3 correction patches from the other targets. Shifting each patch to five possible positions, with two transit templates, made 169 different patches pass at least once. Of those, 56 patches from 34 stars even met the stronger event's weaker-pixel score. Transferring only the removed charge onto a clean background gave six passes, none as strong. A one-pixel deposit had given zero. Subtracting the local baseline, handling the donor's noise, truncating a patch and selecting its center all affect these figures. The patches are not labeled particle events and we have not estimated a particle rate. The exercise demonstrates that measured, unrelated corrections can produce convincing individual matches. [Procedure](tracks.md) · [Placements](placements.csv) · [Mimics](mimics.csv)

## Other new hits

At Kepler-412 the external pixel at (3, 0) had 16.81 electrons/s against 1.62 predicted, a sharp local excess despite the apparently good total projection. At Kepler-719 the expected exterior projection was 2.94 scales against 0.90 observed. Another star on the same detector channel had a particle flag. Only two comparison stars were available there. For each of these events, only one of four deletions of a single pixel preserved the cuts. [Diagnostics](second_checks.csv)

## How to reproduce

Use the [project environment](../requirements.txt). Restore the initial sample with `python checkpoint.py --restore` then the extension with `python resume.py --restore`. Run `python doublet.py`, `python tracks.py`, `python show_pair.py` and `python check_pair.py`. The latter two use only the saved tables.
