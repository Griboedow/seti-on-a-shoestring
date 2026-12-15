# Do cross-products of two copies separate shape from amplitude?

The [earlier calibration](../half_sample/README.md) measured time asymmetry after averaging the copies. Its distance classifier retained only 1 of 160 correctly paired double-strength tent references and accepted 38 of 39 paired longer shot trains. Those results and the backgrounds are known. This follow-up fixes a different statistic before fresh simulated trials. There is no new observation of the sky.

[Rubiola and Vernotte](https://arxiv.org/abs/1003.0113) discuss estimating common power with independent channel backgrounds. [Hinich and Rothman](https://www.la.utexas.edu/hinich/files/Statistics/TR-test.pdf) use third moments to study time asymmetry. The new prediction is that repeated halves can estimate a **scale-free directional moment** while two shorter covariance checks reject some conventional pulse tails. The two halves occupy different times in one receiver. Their errors may be correlated. An unknown phase is selected from the measurement, which itself can bias the products. No assumption of independence is made about the real data.

## Receiver fixed before trials

Reuse the [same simulation and pair search](../half_sample/protocol.md), the 32 tiles per star on the six eligible extension stars, and the same 8, 16, 32 and 64 sample half-lengths cycled by tile. Use seed 3401279, star number and tile. Perform selection and validation unchanged. For diagnostic purposes evaluate shape at the injected coordinates in all trials even when the pair gate fails. Each simulated reference has unit rms before the averaging of adjacent samples and amplitude scaling. Use the same normalized measured mixtures as before.

Within each window estimate frame phase by maximizing the sum of products at the trial lag over possible reference halves, as in the earlier receiver. Keep the same fixed number of complete frames and discard the last sample of **both** halves in each frame because the sample average can cross a boundary. Call the resulting two arrays A and B. Use only terms that stay inside those trimmed halves. With subscripts denoting positive shifts, compute the following averages separately in each usable window.

- q = mean(A B).
- Cₖ = mean((A Bₖ + B Aₖ)/2) for k = 1, 2.
- M = mean((A+B) A₂ B₂/2 − A B (A₂+B₂)/2).

Take equal means of these four quantities over the valid windows of each scan **before** computing ρₖ = Cₖ/q and D = M/q^(3/2). Require at least three windows per scan. A scan passes only if q > 0.10, |ρ₁ − 0.5| < 0.24, |ρ₂| < 0.24 and 0.15 < D < 0.9. Both later target scans must pass and neither later comparison may pass. Missing coverage fails the test. Report pair, shape and intersection separately, without tuning any gate. For an ideal unbroken centred tent process with unit variance and half-sample mixing, the predictions before background and final normalization are q = 1/2, ρ₁ = 1/2, ρ₂ = 0 and D = 25√6/128. In particular q is not invariant under changes of gain.

## Controls

Use the tent reference at 0.5, 1 and 2 times original window rms. At unit input rms test copied uniform, negative exponential, reversed tent, short and long negative shot noise with the [existing parameters](../half_sample/challenge_plan.md). Include two further hard controls at unit rms. One is the fully chaotic [logistic map](https://doi.org/10.1038/261459a0) obtained by mapping the uncentred tent process u to sin²(πu/2). Another uses independent standard Gaussian draws G, with reference values Gₜ − (Gₜ₋₁² − 1)/2. This stochastic process has nonlinear memory. Give both the identical copy structure, mixing and normalization. These are mathematical alternatives, with no claim that either describes emission from a particular star. Save the source hashes before running trials.
