# Can any recent delivery history explain the oxygen with dry minerals?

White dwarfs reveal the material of disrupted planetary systems. Oxygen beyond what known rocks can carry may be consistent with ice, gas or other constituents. It is not a detection of life. Sinking can leave an apparent excess because heavy elements disappear at different rates. Rather than picking a preferred rate or a single start time, we ask for the **shortest lookback time under which any nonnegative common delivery history could supply the oxygen**, then try a carbon-bearing alternative.

## Prior work and source audit

We searched the project, [PyllutedWD](https://github.com/andrewmbuchan4/PyllutedWD_Public/tree/9738ca37ca83710c9aca4b943701373686e07033), its oxygen reanalysis and associated studies, including [asynchronous delivery of water](https://academic.oup.com/mnras/article/519/2/2663/6827922). The project already declined a [meteorite comparison](https://arxiv.org/abs/2605.29811). [GD 61](https://doi.org/10.1126/science.1239447) is a published excess, so simply measuring oxygen or fitting one accretion phase is not a new test. Live Crossref searches were intermittent. The additional prediction here is an envelope applicable simultaneously to an infinite class of time profiles, checked against separately modeled sinking times and separately counted carbon.

The source is a model input compilation. It includes simulations, duplicates, manual edits and alternative reductions. We inspected headers, availability, error flags, names, references and timescale availability before the budget calculation. Freeze these 17 non-variant He-atmosphere rows with measured O, Mg, Si, Fe and Ca and positive stored timescales by source ID: 202, 204, 224, 225, 226, 228, 230, 233, 234, 235, 237, 242, 243, 244, 247, 253 and 347. No use of arbitrary variants or missing optical lines as zero measurements. Retain the source references in the result. Two unrelated rows have an extra CSV field.

## Why an entire history reduces to two endpoints

Consider a fixed mixture, delivered with any nonnegative rate over ages u from 0 to T. For a settling time τᵢ write Hᵢ = ∫ exp(−u/τᵢ) dM(u). If the measured atmospheric metal count is nᵢ, its original amount per unit delivered mass was nᵢ/Hᵢ. With at most rᵢ oxygen atoms per metal atom the atmospheric oxygen budget is at most Σ rᵢ nᵢ Hₒ/Hᵢ.

Normalize exp(−u/τₒ) dM by Hₒ to a probability distribution. Then Hₒ/Hᵢ is the harmonic mean of exp[u(1/τᵢ − 1/τₒ)] under that distribution. The arithmetic mean is at least this large. Hence the budget cannot exceed the largest value of

    B(u) = Σ rᵢ nᵢ exp[u(1/τᵢ − 1/τₒ)]

on the interval. This sum is convex, so the maximum is **max(B(0), B(T))**. Putting all the mass at the maximizing endpoint realizes that value if all capacities are filled. A separate delivery history per mineral permits the looser sum of componentwise maxima. Neither bound applies to material older than T or to independent arrival of oxygen released from the minerals.

## Predictions before opening the abundance comparisons

Use the stored timescales as a first model, with the explicit caveat that the current package ignores those legacy columns. Use multiples of the Mg settling time. Take r = 1, 2, 1.5 and 1 for Mg, Si, Fe and Ca respectively, allowing ferric iron. Multiply this four-mineral capacity by **1.25** for other dry constituents. This is a declared allowance proportional to the modeled present-day budget, not a universal bound on unmeasured chemistry. Repeat with no allowance and 50%, with separate mineral histories and with Fe unoxidized. Test T = 0, 0.25, 1 and 3 Mg times, and find the minimum T to close any gap up to ten Mg times. A closed gap means only that these capacities suffice.

1. Report the rank and lower bound in each system. Require excess in at least 95% of 65,536 independent normal draws of the reported log abundances for a robust model discrepancy at one Mg time. Also count those exceeding 1 − 0.05/17. These are perturbation fractions, not population p-values. Give rectangular ±2-error worst cases and a ±20% relative timescale stress test.
2. Before evaluating carbon, freeze any qualifying systems and the strongest nominal case as a diagnostic. When C is measured with a positive time, add capacity for two more oxygen atoms per carbon atom. Repeat the endpoint argument with carbon included **before** maximizing. Report cases with no carbon information separately. CO₂ can be a volatile. Do not equate any surplus or deficit with water abundance.
3. Independently interpolate the source's Koester He grids with and without overshoot in log timescale against gravity, temperature and log Ca/He, within tabulated bounds only. Use the tabulated coefficients as published, without extrapolating. Give occasional missing entries explicitly. Require a robust case to survive both available grids before prioritizing it. Check the bound numerically with random histories, single bursts and continuous delivery.
