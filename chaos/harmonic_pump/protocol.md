# Can an observed third harmonic supply the changing phase of a drive?

This is a new calculation on the seven previously selected [NICER visits](../xray_pulses/selection.csv). The [earlier harmonic test](../spin_harmonics/protocol.md) used harmonic numbers one and two. Its signal and split-path results are known. The original clock search pooled powers of harmonics 1–4. We have checked that the raw photon files are present. No per-spin third harmonic or new receiver scores have been computed for this study.

[Kuznetsov, Kuznetsov and Sataev](https://doi.org/10.1134/S1063784210120017) derive a negative-doubling phase return in a driven oscillator. The [missing-phase identity](../kick_reference/negative.md) and [full model](../pump_window/README.md) motivate a different prediction here. A third-harmonic phase observed at the **end** of each transition should correct arbitrary drive variations in a three-read fundamental contrast. [Raichur and Paul](https://arxiv.org/abs/0909.4271) find that changes to the pulse profile of Cen X-3 affect inferred arrival times. [Patruno et al.](https://arxiv.org/abs/0902.4118) describe flux-related timing noise in other accreting pulsars. We explicitly test a clock made from ordinary pulse translation. A harmonic of an X-ray intensity profile need not act on the star or represent an external drive.

## Timing, disjoint samples and support

Use the [existing unbinned reduction](../spin_harmonics/moments.py) conventions, clock fits, usable blocks and complete 1–10 keV spins of Her X-1 and Cen X-3. Rebuild exact block starts from good times. Match every original 16-bin detector-parity histogram and the stored fundamental moments. A is descriptive for each object. Require all later visits of the same object for a transfer. These previously analyzed visits provide no new blind sample.

Start each packet at spin 0, 4, 8, … within each usable block. Drop incomplete packets. Never bridge block edges, missing spins or visits. Sum $\exp(2\pi i h\phi)$ over photon spin phases $\phi$ separately by DET_ID modulo four. In the first arm use residue 0 for signal and 2 for reference. In the second use 3 for signal and 1 for reference. The four detector sets are disjoint. Both arms share the old clock, profile variations and observing conditions.

* The signal angle $q$ is the fundamental phase at slots 0, 1, 3 only. The reference angle $p$ is the third harmonic at slots 1, 2, 3. Keep the corresponding fundamental $\tilde q$ on the **same reference photons** for the ordinary-clock comparator. The slot 2 fundamental from the signal detectors is never in the receiver. Harmonic extraction from a complete spin and the earlier block fit are noncausal.
* Use all packets with nonempty samples and nonzero sums in both arms and both comparisons. As a secondary check require $Z_h=\sqrt{2/N}|C_h|\ge3$ for all 18 phasors, where $C_h$ is the unnormalized complex sum of $N$ photons. Also count packets clearing the six third-harmonic checks alone. This is a relative strength diagnostic. It has no calibrated false-alarm interpretation under an unknown profile. Report median strengths, photon totals and mean phase agreement between the two detector groups for each harmonic role.
* In each panel remove blocks with fewer than two surviving packets from all methods. Demand at least 32 remaining packets per visit. Insufficient support is unavailable. No trial reselects an angle, alignment, energy band or amplitude threshold. Predict that all later visits of both objects have structural support. Expect a lower median third-harmonic strength than the fundamental on the same reference photons. Strong-panel coverage is uncertain.

## Clock comparison and reported signal

At known $\delta=\pi/32$, let $x_{j+1}=-2(x_j+d_j)+c+\gamma_{j+1}$ with $d_1=\pm\delta$ and $d_0=d_2=0$. Define

$$
R=2q_0-3q_1+q_3,\quad H=p_1-2p_2+p_3,\quad S=R-H.
$$

If $q=x$ and $p=\gamma$, up to independent affine phase drifts, $S=4d_1$ irrespective of $x_0,c,\gamma$. Use $H_1=3(\tilde q_1-2\tilde q_2+\tilde q_3)$ as a competing reference. A rigid pulse translation by $a_j$ changes either corrected contrast by $-2\Delta^3 a_0$. An ordinary shift of $2d_1/3$ on **slot 2 alone** adds exactly $4d_1$ to both. This smaller single displacement is a physical ambiguity for the statistic.

For each reference compare mean $\cos(R-H)$ to the same comparison with the next retained reference packet cyclically within its block. Each reference packet is used once per comparison. This permutation is a control for coincident structure, not an adjacent-time estimate. Report the two arm scores and the smaller paired improvement. Require ≥0.10 improvement in each arm for a timing relation. For the unmodified sky require the [previous sign gates](../gap_bridge/protocol.md) in both arms, mean $\cos(2S)\ge0.4$, absolute mean of $\cos(4S)\le0.35$, minority ≥0.20, and agreement of the signs of $\sin S$ ≥0.80. Assign zero to positive. A third-harmonic candidate must pass both timing and sign criteria in every later visit. Neither the shifted third harmonic nor the matched ordinary clock may pass the sign test there. Report failures component by component.

## Conditional sensitivity

Test both signs on every supported packet. Add a common ideal negative-doubling trajectory to the measured fundamental angles and its three drive phases to the measured third-harmonic angles. Use any initial state and drive, since only $S+4d_1$ remains. Verify the identity independently with an explicit forward trajectory. The simulated moment rotations preserve measured magnitudes and noise. They do not specify a simultaneous nonnegative light curve. Check a rigid circular shift on slot 2 by $2d_1/3$ using the Fourier shift law on both estimators with identical photon budgets. Report each arm's accuracy, both arms correct together and the fraction jointly correct over all scheduled packets, charging losses.

Require ≥90% joint accuracy for the third-harmonic contrast and ≥8 percentage points over the matched $H_1$ read-noise comparison in every later visit of at least one source for useful readout under this definition. The comparison asks which measured residual better preserves the same imposed contrast. It cannot identify the actuator. Report $\pi/16$ as a larger diagnostic only. Also show the ideal-reference limit using just $R+4d_1$, assuming an exact external drive measurement at no photon cost. This last benchmark is outside the matched comparison. A sensitivity miss cannot exclude a hypothetical signal.
