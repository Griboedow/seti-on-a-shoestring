# Can an orbit-synchronous star imitate a brilliant night side?

In the [first run](recovery.csv), 38/59 planet models with an extra 500 ppm on the night side and 250 ppm on the day side passed twice. A day-only control gave zero. This looks specific, but it does not test the missing fundamental of the star. We checked the project's [orbital brightness controls](../clockwork/findings.md), [camera and harmonic fits](../heatfront/flares/findings.md) and [optical phase literature](plan.md). Stellar surface structure can make orbital harmonics. We test the exact ambiguity left after we use a **total secondary eclipse as the absolute flux reference**.

Our night component is W = (1 − cos θ)/2 times the visible fraction (1 − H), with θ = 0 at mid-eclipse. Let the planet have the same day-only term as before, but give the star a sinusoid −A cos θ/2. With the constant offset fitted freely, it differs from a planetary night of amplitude A only by A H sin²(θ/2). At eclipse the distinctive light nearly vanishes by construction. For a circular orbit the remaining contrast is bounded by

    A sin²[π (T14 + Δt) / (2P)]

on every covered exposure of length Δt. Eclipse averaging and finite cadence make this an upper estimate under our template. No spots or active longitudes are claimed here. The stellar sinusoid needs a special phase and remains a stress test.

## Locked comparison

Keep the same 59 paired targets, masks, errors and fits. At A = 500 ppm, compare the decision on the planet model with the decision after moving the entire night component to the star. Leave the 250 ppm day term on the planet and continue to occult that term. Predict that at least 90% of the planet passes also pass the stellar substitution. Give counts for 100 and 2,000 ppm. Repeat with the stellar longitude offset by ±45° and ±90°. The first sine remains free. Check whether modest phase changes prevent a repeat.

To measure the information in the entire time series, take the difference between the two 500 ppm waveforms, remove every nuisance column including both fitted planet terms and also keep the raw squared difference. Estimate a diagonal noise scale for each quarter from the greater of the photon errors and the robust scatter of consecutive differences divided by √2. Sum squared residuals in those units over all eligible cycles, assuming approximately white noise and known phase. Report the resulting ideal contrast and the amplitude needed for a norm of five. Correlated noise, incorrect brightness laws or eclipse geometry can change these quantities. These samples have already contributed to a null search and to the first positive simulations. This is a new check of an explanation, without a new target selection.
