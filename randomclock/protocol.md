# HD 139139 • can repeated crossings on different orbits share one plane?

## Scope and prior work

The input is [a transcription](events.csv) of [Rappaport et al. 2019, Table 1](https://backend.orbit.dtu.dk/ws/files/192642324/stz1772.pdf#page=4), also in the [preprint](https://arxiv.org/pdf/1906.11268#page=4). BKJD means BJD minus 2454833. Parentheses are interpreted as uncertainty in the printed last digits. I read the published table while designing this test. No pair assignments, fitted inclinations, relabelings or sensitivity calculations have been run. This is a retrospective test devised with knowledge of the star’s unusual light curve. No raw photometry or new event detections enter it.

[Rappaport et al.](https://doi.org/10.1093/mnras/stz1772) looked for periodic subsets, integer matches between intervals, depth versus duration trends, arrival statistics and several detailed astrophysical configurations. Section 6.1 discusses the number of transits expected from a 3:2 chain. [Schneider](https://arxiv.org/abs/1910.02846) considered two appearances and an eccentric belt, using a representative duration. [Alonso et al.](https://arxiv.org/abs/2310.10332) searched two later CHEOPS campaigns and tested observability. I also found a [2025 meeting abstract](https://baas.aas.org/pub/2025n2i160p17/release/1), with only partial text available to this search. I did not find the following joint assignment test in the accessible studies. No priority claim is implied.

## Physical prediction

Consider compact opaque objects orbiting star A on **different circular paths in one plane**, with each contributing exactly two consecutive crossings during the chosen interval. Timings alone give a period for each hypothetical pair. That period fixes a speed. The measured depth sets an approximate radius, and the duration at that speed fixes an allowed chord. The inferred inclinations for different bodies must agree. Each dip can belong to at most one pair. Other events may have unrelated causes. Even a positive result would also be compatible with natural occulters.

Use all published events except number 2, flagged by the authors for a thruster firing and low depth. Use the closed interval [L, U] from the first to last listed center. This discards the margins of the full campaign outside the listed events. Assume that no intermediate or third transit is missed within that interval. Gaps in coverage and detection incompleteness can break this assumption. For i before j set P = t_j − t_i in days. Keep the edge only if t_i − P < L and t_j + P > U. A valid edge starts strictly before and ends strictly after the midpoint. This follows by comparing P against both outer margins. In particular P > (U − L)/3 is necessary. A requirement P > (U − L)/2 would discard valid configurations.

Use M = 1 solar mass and R = 1.14 solar radii for A, following Section 5.5 and Table 2 of Rappaport et al. Use nominal solar GM = 1.3271244 × 10²⁰ m³ s⁻² and radius 695700 km. Let A = [GM (86400 P / 2π)²]^(1/3) / R and u = |cos i_orbit|. The impact parameter is b = A u. Use inverse-variance weighted mean depth d in ppm and k = sqrt(d / 10⁶). Ignore limb darkening and dilution for this radius proxy. Require b ≤ 1 − k, a complete crossing. Interpret the published duration as an estimate of first-to-fourth contact. The exact circular prediction in hours is [Winn 2010, Eq. 14](https://arxiv.org/pdf/1001.2010#page=4).

~~~text
D(u) = 24 P / π × asin( sqrt((1 + k)² − (A u)²) / (A sqrt(1 − u²)) )
~~~

For each pair define the inverse-variance weighted duration m and its formal standard error s. Denote the two reported durations and errors by D_i, D_j and s_i, s_j, and the individual depths and errors by d_i, d_j and e_i, e_j. Use the following fixed tolerance.

~~~text
Q(u) = (D_i − D_j)² / (s_i² + s_j²)
     + (d_i − d_j)² / (e_i² + e_j²)
     + (m − D(u))² / (s² + (0.05 m)²)
Q(u) ≤ 7.815
~~~

The threshold is the conventional 95th percentile for three independent Gaussian contrasts at fixed geometry. It serves only as a compatibility rule. The 5% shared tolerance allows modest discrepancies in the reported duration convention. Unknown shape covariances, limb darkening, orbital eccentricity, mutual tilts and dilution can cause larger deviations. Center errors are tiny compared with the relevant periods. Use tabulated centers for the primary test and perturb them in a diagnostic.

## One primary statistic and its chance control

For each edge invert the monotone D(u) to find its complete allowed interval of u. Compute **K**, the maximum number of disjoint compatible pairs at one common u. This is a bipartite maximum matching, solved at each possible lower endpoint including zero. The active set can only gain edges at these points. Use closed intervals. Keep ties in the score and give an illustrative assignment, without interpreting it as an orbital solution. Also report the successive upper bounds from timing alone, from consistency of the two measured shapes alone together with timing, and from allowing each compatible pair its own inclination. No stability or resonant spacing requirement is imposed.

Keep all timestamps fixed. Randomly reassign complete (duration, depth, both shape errors) bundles among sites **within each half of the time span**, independently. This preserves first-to-last shape changes, the instantaneous rate pattern, the closeness of all arrival times, and the empirical association between shape and precision. Reject a draw if any neighboring nominal events would overlap, meaning a center separation in hours smaller than half the sum of their durations. Sample 49,999 accepted permutations with NumPy PCG64 seed 139139. In each repeat the entire edge search, inclination optimization and matching. Report (1 + count of K_random ≥ K_observed) / 50,000, including ties. Flag an excess only if K ≥ 3 and this upper rank is at most 0.01. No individual pair receives a significance. The conditional null assumes exchangeability within each half apart from the overlap rule. It cannot model a time-dependent detection pipeline.

Report separately and descriptively the K distribution under 9,999 global relabelings and under 9,999 relabelings within equal temporal quarters. Also recompute the observed K including event 2, at R = 1.09 and 1.17 solar radii, with a pointlike duration convention k = 0, and with the model allowance changed separately to 0% and 10%. Perturb published centers by their independent quoted Gaussian errors for 2,000 additional runs recomputing the interval and the edge set. None of these diagnostics can promote a result.

## Sensitivity conditional on the published event times

Construct 300 mock catalogs at each of 0, 2, 4, 6, 8 and 10 genuine repeating pairs. Use the original times and random within-half shape permutations for the remaining measurements. In each mock select disjoint timing-allowed edges greedily in random edge order, restarting if necessary. Draw a common u uniformly from zero to 0.95 divided by the largest selected A. For each selected edge draw a common true depth from the empirical depths with replacement and compute its common true duration from the circular equation. Add independent Gaussian noise at each selected site using the site's permuted shape errors. Redraw if any resulting duration or depth is nonpositive or the nominal events overlap. For zero pairs this is a random control. If a level is infeasible report it. No star is observed afresh by this experiment.

For every mock recompute its own reference distribution with 199 accepted within-half permutations. Apply the same rank and K threshold, including ties. Report the detection fraction with a binomial interval, the K distribution, and how often the recovered maximum is no greater than the real one. These are counts conditional on selected event times, the stated geometry, measurement error model and detection of both appearances. They cannot exclude other repeating bodies, grazing or eccentric trajectories, the second star, time-variable extinction or previously missed events. The test only asks whether these published dips make a convincing set of repeated crossings in one circular plane.
