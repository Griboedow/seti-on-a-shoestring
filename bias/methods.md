# Auditing a local baseline on masked Kepler light curves

The [diagnostic protocol](protocol.md) was fixed in `2dbf4f4`. The [survey design](../relay/protocol.md), the [ten predictions](../relay/predictions.csv) and the [input lock](../relay/lock.json) belong to the earlier analysis. Its Kepler-27 result motivated this audit. No directions are added to the validation sample.

## What stays fixed

We use the original reader, orbit geometry, exposure integration, control interpolation and rotation code in [relay/model.py](../relay/model.py). We independently compute the two baselines and compare the median against the original implementation. The analysis verifies the original code and selection digests, the exact finite support, the squared usable weights, coverage, signed scores and ranks in each half. Both filters use the same quarter-specific circular offsets. The recorded cadence numbers form the regular grid even where a timestamp is unavailable. Actual measurements at missing times stay missing.

At offset x = −24,…,+24 let n be the number of usable points, S and T the sums of x and x², and Y and U the sums of flux and flux times x. The fitted level at zero is (TY − SU)/(nT − S²). We require seven retained measurements even in a truncated window. Subtracting a constant from the inputs and restoring it afterwards improves numerical stability. The line and median reductions separately compute 1.4826 times the median absolute deviation after subtraction and clip the normalized residuals at ±5. We retain the survey's minimum counts and scale checks per quarter.

The signed standardized score z uses the mean and standard deviation of 9,999 rotations of the orbit weights. A small rotation rank indicates an unusually high score under this approximate timing null. In the direction tables, ineligible rows retain the original convention of z = 0 and rank = 1. Summaries exclude them. The ten frozen directions retain their original order in [frozen.csv](frozen.csv). A direction's order among all usable directions differs from its host's order based on the single highest score. Retaining an original direction in the top ten requires both winning at that host and placing the host in the first ten.

The population statistic averages the products of early and late z within each star, then weights the stars equally. For a null replicate we use a common later quarter offset for all directions on the same host. We compare three versions in [population.csv](population.csv), with median in both halves, line in both halves, or the original early score and a line for validation. None of these diagnostics changes the original validation rule.

## Separating a transit gap from other gaps

We reconstruct the finite-time, quality-zero, two-flux mask directly from the archived arrays, verify that applying the catalogue transits reproduces the survey mask, and calculate the median **cadence index** under each mask. The difference in median indices, quality only minus quality with transits, is the exact differential response to a noiseless unit slope per cadence. Its sign flips with the slope. A two-cadence offset is about 59 minutes. Count positions before applying the survey-wide minimum number of usable events.

* **One row per cadence group and host.** The direct group is the union of usable exposures with positive visibility for any direction and at least one valid set of four times. The other group contains all remaining supported exposures. It can include off-event control terms. We count a particular cadence once even if several directions overlap. [Early](early_cadences.csv) · [Late](late_cadences.csv)
* **One row per direction and half.** The ramp response uses the original direct visibility weights. Apply the same four-time contrast to the full differential response series, including its values in both interpolation slots at every shifted time. Divide both weighted sums by the total direct weight. Units are days of displacement for a unit ramp per day. Values of absolute magnitude ≤10⁻¹⁰ count as zero. The plus2 and minus2 columns are weight fractions. [Early](early.csv) · [Late](late.csv)
* **An independent trend estimate.** Compare two flanking 24-slot stretches separated by the 49-slot filter window. Use the change of median flux per change of median cadence number, then multiply by the mask displacement and divide by the median reduction's scale. We score predictions ≥+0.1 and ≤−0.1 in those units. A positive measured change means the running median left a brighter residual than the line. The bridge check replaces transit samples in the baseline by a line between unmasked points, keeping quality gaps and avoiding extrapolation. Its score is the original residual minus the bridged residual. Actual transit flux never enters the fit.
* **Negative control.** Rotate the flanking slope by half the regular quarter grid and keep the original mask displacement. Compare signs on rows where both predictions and the measured difference are defined and the rotated prediction is nonzero. A measured tie counts as half. The prediction counts before this pairing appear in [frequencies.csv](frequencies.csv). [signs.csv](signs.csv) reports paired pooled fractions, equal-host means, and quartiles across the within-host medians. Time correlations, recurring activity and unequal gaps prevent treating the exposure counts as independent trials.

The [conditions table](conditions.csv) is an exploratory summary. Within each half, group eligible hosts by the fraction of **other** supported exposures with usable slopes for which the absolute prediction reaches 0.1. Form three approximately equal groups, breaking ties by KIC. First compute each host's fraction of directions changing sign or moving by at least 1 in z and its median absolute change. Then report the mean fractions and median typical change across hosts. This comparison describes the role of stellar variability and transit masks together. A line fit can also change the noise scale and attenuate genuine signals.

## Numerical and injection controls

The [examples](examples.csv) comprise the frozen ten and three geometry-based cases. The latter use the largest squared-weight direction per eligible host. Order those by the affected weight fraction and choose the nearest index to p times (n−1), with p = 0.10, 0.50 and 0.90. [inject.py](inject.py) checks noiseless constant, rising and falling curves at every supported cadence, both before and after the transit veto. It compares their direct and four-time weighted responses against the analytic prediction. [Early ramp checks](early_ramps.csv) · [Late ramp checks](late_ramps.csv)

For signal injections, add A × visibility × original quarter scatter to PDC-SAP before either reduction. We keep the original usable cadences, recompute each filter, its normalization and rotations, and report the change in weighted direct flux or contrast divided by A times the sum of squared usable weights. A value of 1 corresponds to unchanged normalized gain, with neither attenuation nor subtraction of injected light in the controls. Both normalization and clipping can change this response. The standardized score change is a separate measurement. [Early injections](early_injections.csv) · [Late injections](late_injections.csv)

## Reproduce

Use the [repository requirements](../requirements.txt) and the completed [relay data cache](../relay/README.md) with its original tables. The audit makes no network requests. Run one command at a time from this directory.

```text
python checks.py
python audit.py early
python inject.py early
python audit.py late
python inject.py late
python report.py
python figure.py
```

The audit caches per-host outputs under an ignored directory keyed by the estimator code and original lock. Rebuild that cache if replacing the original inputs. The optional `--watch` flag waits for the survey's per-host completion markers and final tables. `python report.py --early` creates interim summaries from Q0–8 only. A complete report overwrites those interim files.

This study uses NASA Kepler PDC-SAP light curves archived by MAST and orbital parameters from the NASA Exoplanet Archive. The [original survey](../relay/README.md) provides the data sources, input filenames, SHA-256 digests and masks.
