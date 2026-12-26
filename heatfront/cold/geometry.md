# A finite beam makes cold emission expensive

Suppose a grey thermal component contributes **0.50 mJy directly to the fitted point-source amplitude** on LHS 1817 in every VLASS image. A very cold source needs a large solid angle. Much of its light can fall outside the fit. Raising its temperature reduces that loss but increases its bolometric cost.

For the tightest Quick Look beam (2023), even arbitrary placement and mixing require **at least 8.00% of the binary luminosity** at a 3 GHz effective frequency. The 2023 Single Epoch reduction gives 8.27%. They use the same observation. At an optimistic 4 GHz these numbers fall to 1.63% and 1.67%. The corresponding minimum integrated 545 and 353 GHz flux densities from the Quick Look beam are 4.49 and 3.52 Jy at 3 GHz, or 1.24 and 1.39 Jy at 4 GHz.

These are requirements for a hypothetical contribution under a Gaussian restoring beam. The source varies and no such steady contribution is established. The [integrated forecasts](forecast.csv) remain the primary comparison with the submillimetre sky.

## Bound

Write t = T − T₀ with T₀ = 2.7255 K. Each sightline can have a nonnegative mixture of grey emitters, weighted by visible area and grey emissivity. The weights sum to at most one. Fill any remainder with t = 0. Integrals below include that mixture. For isotropic emitters, net power above the microwave bath is

~~~text
P = 4 d² σ ∫ [(T₀+t)⁴ − T₀⁴] dΩ .
~~~

Let K be the linear response of the fitted amplitude to unit flux at a sky position. Choose a nonnegative upper envelope U ≥ K with U ≤ M, and let I(q) = ∫ U^q dΩ. The derivative of Planck radiance with temperature is at most 2 k ν²/c². The fitted contribution F therefore requires A = F c²/(2 k ν²) ≤ ∫ U t dΩ. Hölder's inequality gives

~~~text
∫ t dΩ ≥ A/M
∫ tⁿ dΩ ≥ Aⁿ / I(n/(n−1))^(n−1)     for n = 2, 3, 4.
~~~

Apply these bounds term by term in the fourth-power expansion. At a second frequency b, Planck radiance B is convex in temperature. By Jensen's inequality, the total flux density is at least

~~~text
I(1)/M × [B_b(T₀ + A/I(1)) − B_b(T₀)] .
~~~

## Response and numerical check

For Gaussian beam area Ω, the ideal central pixel has M = 1 and I(q) = Ω/q. A continuous uniform-noise Gaussian matched filter has twice those moments. The actual [sampled fit](../radio/measure.py) also removes a constant background. For fitting weights wᵢ applied at pixels i, drop the negative terms to make U = Σ max(0,wᵢ) Bᵢ from the translated unit-height beams. Its first two moments are exact Gaussian overlap integrals. For q between 1 and 2, I(q) ≤ I(1)^(2−q) I(2)^(q−1).

Bound M by Cauchy–Schwarz on the positive weights and the beams. The sum of squared beams on an infinite pixel lattice is maximized at a lattice node because its Fourier coefficients are positive. [Code](geometry.py) sums ±32 pixels with an analytic Gaussian tail bound. [Response coefficients](response.csv) tabulate M and the first two moments divided by Ω. The latter normalization applies only to the moments.

To check the scale, [construct](witness.py) a trial sky with temperature proportional to the cube root of the positive fitted response, cutting off below 5 K. In the 2023 Quick Look beam, one example [returns 0.500 mJy](witness.csv) with 13.66 K at the center, consuming 11.10% of the binary light. Doubling the spatial sampling changed the estimated power by less than 0.1% relative. This example tests the inequality and normalization. It assumes no particular orbit, heating mechanism or material supply.

These calculations assume a common grey opacity and no amplification or frequency redistribution. Real interferometric filtering, deconvolution artifacts, sidelobes, wideband color corrections and calibration errors can change the fitted response. [Results for each map](geometry.csv) are conditional on the restoring-beam approximation.
