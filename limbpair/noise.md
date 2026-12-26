# How much could correlated noise change the recovery?

## Scope of this retrospective check

The [primary test](plan.md) failed on the preselected visits. During review we saw that noise correlated over several minutes could give much larger errors and change the simulated recovery rates. A preliminary calculation on the four white-light curves already used the published kernel parameters and fixed photometric weights. We keep the original target, sign, six-radius spacing, 12–50 minute window and decision. This check cannot rescue a miss.

We checked the project, the [DREAMS archive](https://doi.org/10.5281/zenodo.16125662) and [Espinoza et al., §2 and Table 1](https://arxiv.org/abs/2509.05414). Additional OpenAlex and Crossref queries returned 503. The authors fit a Matérn 3/2 Gaussian process to individual visits. Our question is how much that model changes errors on **leading minus trailing opacity** and recovery across four spacings.

* For each visit use the published marginal medians of the amplitude A in relative flux and scale ρ in days. For times in minutes, use d = √3 |Δt| / (1440 ρ) and K = A² (1 + d) exp(−d). Add K to the diagonal measurement variance including white jitter. Treat visits as independent.
* Carry that covariance C through the original response matrix W. Its four rows map a light curve into four opacity differences. Each visit gives a 4 × 4 covariance W C Wᵀ. Retain the original combination weights in the first comparison. Also try weighting the visits by the propagated inverse variances. Show how halving A affects the first comparison.
* As a further check specified before its calculation, refit all linear coefficients by generalized least squares with this C. Hold the geometry fixed. Check that removing K recovers the original point estimates and formal errors.
* For each injected spacing and strength, simulate 50,000 sets of four visits at the median kernel parameters. Use 0, 2, 5, 10 and 20% opacity on one side, with directions equally likely. Add noise jointly over all fitted spacings and rerun selection and validation. Compare the original fixed error scales, the propagated scales and the generalized fit. This tests a specific data-generating model. It does not measure the actual rate of false positives.
