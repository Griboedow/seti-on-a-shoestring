# How much could correlated noise change the recovery?

## Scope of this retrospective check

The [primary test](plan.md) failed on the preselected visits. During review we saw that noise correlated over several minutes could give much larger errors and change the simulated recovery rates. A preliminary calculation on the four white-light curves already used the published kernel parameters and fixed photometric weights. We keep the original target, sign, six-radius spacing, 12–50 minute window and decision. This check cannot rescue a miss.

We checked the project, the [DREAMS archive](https://doi.org/10.5281/zenodo.16125662) and [Espinoza et al., §2 and Table 1](https://arxiv.org/abs/2509.05414). Additional OpenAlex and Crossref queries returned 503. The authors fit a Matérn 3/2 Gaussian process to individual visits. Our question is how much that model changes errors on **leading minus trailing opacity** and recovery across four spacings.

* For each visit use the published marginal medians of the amplitude A in relative flux and scale ρ in days. For times in minutes, use d = √3 |Δt| / (1440 ρ) and K = A² (1 + d) exp(−d). Add K to the diagonal measurement variance including white jitter. Treat visits as independent.
* Carry that covariance C through the original response matrix W. Its four rows map a light curve into four opacity differences. Each visit gives a 4 × 4 covariance W C Wᵀ. Retain the original combination weights in the first comparison. Also try weighting the visits by the propagated inverse variances. Show how halving A affects the first comparison.
* As a further check specified before its calculation, refit all linear coefficients by generalized least squares with this C. Hold the geometry fixed. Check that removing K recovers the original point estimates and formal errors.
* For each injected spacing and strength, simulate 50,000 sets of four visits at the median kernel parameters. Use 0, 2, 5, 10 and 20% opacity on one side, with directions equally likely. Add noise jointly over all fitted spacings and rerun selection and validation. Compare the original fixed error scales, the propagated scales and the generalized fit. This tests a specific data-generating model. It does not measure the actual rate of false positives.

## Result

**The failed prediction stays failed.** At the frozen six-radius spacing the [two validation visits](noise_pairs.csv) gave a joint difference of −0.657% between leading and trailing opacity. Propagating the published covariance raised the error from 0.883 to 2.813 percentage points. The signed score fell from 0.74 to 0.23. Even halving the correlated amplitude left an error of 1.512 points. Reweighting the visits gave a score of 0.24.

The generalized least-squares fit changed the sign in **both** validation visits. The combined difference became +1.527% ± 2.199 percentage points, opposite to the frozen prediction. The two selection visits still disagreed in sign. [Estimates and kernel parameters](noise.csv)

## How often did the rule pass?

Each cell gives the percentage of 200,000 simulated four-visit sets passing the full rule. All rows use the same noise draws at each spacing and share them between opacity levels. Only the treatment of noise in the fit and the combination differs.

| Analysis under correlated noise | No patch | 2% opacity | 5% | 10% | 20% |
|---|---:|---:|---:|---:|---:|
| Original photometric fit and fixed error scales | 5.410 | 11.78 | 37.07 | 56.43 | 58.36 |
| Original fit, propagated errors for selection and combination | 0.027 | 0.26 | 6.03 | 55.82 | 95.10 |
| Generalized least squares with the generating covariance | 0.0385 | 0.50 | 14.67 | 83.89 | 95.39 |

Short sign-flipped blocks can miss longer correlations. Keeping the original scales under this model makes the score threshold easier to reach, but also makes the agreement requirement too tight. The latter can reject even strong injections. [Counts by spacing](noise_trials.csv) include a stricter column `exact` requiring both the correct direction and spacing.

These are **conditional simulations**. The kernel parameters come from the same observations. Their marginal medians need not describe a likely joint fit, especially for visit 001. We use the analytic stationary kernel evaluated at sample centers. We do not replicate the authors' full fit or propagate uncertainty in the noise parameters. A localized flare and rotating spots need not follow this process. The result illustrates sensitivity to the noise assumption and supplies no empirical survey-wide false alarm rate.

## Reproduce

Run `python fit.py` and `python noise.py` here using the [project requirements](../requirements.txt). The [script](noise.py) reads the same verified archive as the [primary fit](findings.md). It whitens the transit model by Cholesky decomposition and fits independent leading and trailing columns by QR. Their difference gives the opacity contrast. It verifies the original weights in the diagonal case and the response to each patch in both fits.

For the trials the script stacks both sets of four response rows into an eight-row matrix. The resulting 8 × 8 projected covariance permits direct Gaussian draws jointly over methods and spacings. The fitted baseline vanishes under the projections. The [original decision rule](transfer.py) selects a spacing from 001 and 002 for each trial, then evaluates 003 and 104. This simulation holds error scales fixed within each method.
