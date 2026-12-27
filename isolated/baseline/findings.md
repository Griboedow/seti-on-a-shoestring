# Why a short comparison missed 11 dimmings

**TESS recovered 11 of 13 dips with distant reference frames and none with nearby ones.** These are the same 13 exposures measured twice. All the stars were already marked variable. No loss passed either test at 92 usable shifted times. The result shows how to lose a broad dip by including the eclipse itself in the reference.

![Aperture measurements of 13 central images and 92 offset controls. Changing the reference increases the measured loss substantially at eleven of the thirteen Gaia times.](levels.png)

## A separate test after an exploratory result

We saw three matches after lengthening the baseline in the [original experiment](../sky/findings.md). Before looking at more TESS images we [specified a paired comparison](plan.md) on all 16 other regional stars with simultaneous coverage. All 16 failed the discovery selection. The Gaia data and labels were already known. Twelve positions fall in sectors 1–19 and four in sector 20. The [aliases](names.csv) include two sources already classified ECL by Gaia, 5484668190407357056 and 2253088376890879488. Their eclipsing classifications take precedence. We use them only to check the method.

The exposure containing each Gaia time was fixed. Both measurements had to show a loss in two reductions, centered within one pixel with quiet reference apertures. The short comparison used up to six half-hour frames on either side. The long comparison used frames 10–20 hours away. We retained the original date even when another frame looked deeper.

| Outcome | At Gaia time | At paired control times |
|---|---:|---:|
| Both detect a loss | 0 | 0 |
| Short only | 0 | 0 |
| Long only | 11 | 0 |
| Neither | 2 | 92 |

The 92 controls are repeated measurements of 16 stars, including 79 controls on the 13 with usable centers. They are correlated. The three unpaired observations had a quality mask or inadequate reference coverage. Among the 11 long-only detections, ten also passed the adjacent-frame, depth and five-control checks. The remaining one, Gaia 5479369437715439744, had only four usable long controls. It would also have failed the [aggregate outlier count test](../sky/selection.csv). The other count miss, 4759113867535959552, showed no corresponding drop and has 43% multi-peak detections in Gaia.

## Did more reference frames alone explain it?

After seeing those counts we [specified an equal-size check](equal.md) on the same images. We used four frames per side in each measurement, a fixed two-pixel aperture, a median sky subtraction and no fitted noise scale. Across the 13 times the median estimated loss went from 12% of the Gaia-based prediction to 90%. The median **paired** increase was 73%. At 11 of 13 times the increase exceeded half the predicted loss. This happened at zero of 92 controls, where the median change was −0.4%. One control on the badly blended source gave a −906% change. We retain that outlier.

The data support depressed reference levels close to the observation. They do not measure an eclipse duration or eliminate sensitivity to asymmetric changes. These variable stars provide a check of the procedure. They cannot estimate the prevalence of missed eclipses among quiet stars.

## Sensitivity to an isolated event

We added a loss at the Gaia depth to each real central image, leaving its reference unchanged. Counts are **additional** crossings of the two-reduction threshold. Existing hits have no room to improve.

| Image group | Available below threshold | 40 s | 300 s | 1,800 s |
|---|---:|---:|---:|---:|
| Central, short | 13 | 0 | 1 | 7 |
| Central, long | 2 | 0 | 1 | 2 |
| Controls, short | 92 | 1 | 18 | 88 |
| Controls, long | 92 | 0 | 18 | 80 |

On the shifted controls even an entire exposure at the predicted depth was easier to detect in the short test. Both windows have low sensitivity to events lasting only seconds. Keep both timescales explicit in future searches.

[Targets](ranked.csv) · [Products and hashes](files.csv) · [Scores](windows.csv) · [Paired counts](comparison.csv) · [Equal-frame measurements](equal.csv) · [Individual frames and selected references](profiles.csv)

## Reproduce

Run these commands from the repository root with [the same dependencies](../sky/methods.md).

```sh
python isolated/baseline/verify.py
python isolated/baseline/compare.py
python isolated/baseline/equal.py
python isolated/baseline/profiles.py
python isolated/baseline/plot.py
```

The [frame profiles](profiles.py) give the flux change in e⁻/s relative to the covering exposure after median sky subtraction. The fraction column divides by the estimated loss in the aperture. The near and far columns mark the eight reference images in each calculation. Run with `--write` to recreate the table.

The [verifier](verify.py) checks the selected targets and reruns the two reductions and equal-size measurements from the saved frames. Each NPZ holds the retained exposures for the corresponding sector and source ID. To refresh the catalog queries run `positions.py --names` in a working copy. To check a new archive retrieval, run `download.py` then `verify.py --zips` from this folder. TESScut can repackage a product. Check the actual selected samples as well as file hashes. These are NASA TESS data obtained through [MAST](https://mast.stsci.edu/tesscut/).

[Overview](../README.md)
