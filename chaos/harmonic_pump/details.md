# What the corrected contrast can distinguish

## A varying drive at the end of each update

Write $\gamma_j$ for the drive phase entering the transition that **ends** at spin $j$. For $d=\pm\pi/32$ let

$$
x_1=-2x_0+c+\gamma_1,\qquad
x_2=-2(x_1+d)+c+\gamma_2,\qquad
x_3=-2x_2+c+\gamma_3.
$$

Substitution gives $2x_0-3x_1+x_3=4d+\gamma_1-2\gamma_2+\gamma_3$. Thus a fundamental phase $q$ and an auxiliary phase $p$ measured at the specified ends give

$$
S=2q_0-3q_1+q_3-(p_1-2p_2+p_3)=4d\pmod{2\pi}
$$

if they follow $x$ and $\gamma$ up to independent affine phase errors. Each coefficient vector separately annihilates an offset and a slope. Using the start of each transition instead changes the required correction. The ideal rule needs no initial state or fundamental at slot 2. A full third-harmonic sample at that slot remains essential.

The [driven oscillator](../kick_reference/negative.md) motivates the integer coefficients. NICER records arrival times. A profile harmonic does not establish an oscillator driving a previous or subsequent spin. The timestamp at a completed spin and the clock fitted from its whole block make this a noncausal diagnostic.

## A smaller ordinary phase change

For a rigid circular shift by $a_j$ in spin $j$, the Fourier sum $C_{h,j}=\sum_\ell\exp(2\pi i h\phi_{\ell,j})$ acquires a factor $\exp(iha_j)$ for **every** photon in the shifted profile. The third-harmonic phase and three times the fundamental phase both advance by $3a_j$. The change in either corrected contrast is exactly

$$
2a_0-6a_1+6a_2-2a_3=-2\Delta^3 a_0.
$$

In a fixed translated profile the unshifted offsets are constant and the entire score reduces to this third difference. With changing shape and photon noise the formula applies to the *change* caused by a common translation. Either $a_2=2d/3$ alone or $a_1=-2d/3$ alone produces $4d$. These are the smallest absolute single-slot translations giving that response when $|4d|<\pi$, because the largest coefficient magnitude is six. At slot 2 only the reference contributes to the measured change. Recording the two components separately or a stable additional profile feature could distinguish particular alternatives. The scalar $S$ cannot.

The original replay rotates the fundamental and reference moments independently according to an ideal map and drive. Arbitrary rotations of moments need not be consistent with one nonnegative intensity profile. The rigid competitor is consistent with a circular translation of a whole measured profile, including its shot noise. It preserves counts and Fourier magnitudes. Both replays condition on a supplied frame, leave the original clock fit unchanged and keep photons inside each spin. A physical propagation delay can cross a spin boundary and would need a common latency to accommodate both signs. The two displacement magnitudes are angles in different mathematical models. No comparison of power or actuator cost follows.

## Exposure and bookkeeping

The [reduction](extract.py) uses 1–10 keV events in spacecraft TT and reconstructs the original good-time edges. The seven visits contain 9,308,580 events on the previously retained complete spins. The selected roles inside complete packets use **6,850,867 distinct photons**. Signal detectors have DET_ID residues 0 and 3 modulo four. Their reference partners have residues 2 and 1, respectively. Neither arm borrows a photon from the other or from another packet. The two reference statistics deliberately reuse the same assigned events in separate comparisons. The clock fit is shared and had access to all four harmonics, including the hidden spin. Disjoint samples do not remove common variability or imply independent outcomes.

For each observation ID, the stored q, p and clock arrays have dimensions packet, arm and three local slots. They contain complex sums. The two count arrays nq and np refer to the signal and reference respectively. Block identifies the earlier histogram offset, and tick is the native start within that block. No background, live-detector or additional dead-time correction was applied. All Cen X-3 visits postdate [NICER's optical light leak](https://heasarc.gsfc.nasa.gov/docs/nicer/analysis_threads/light-leak-overview/). The original size cut favors bright observations. Profile changes and instrumental variations remain plausible reasons for residual phases.

The strength statistic is a diagnostic of exposure. Conditional on $N$ independent uniform phases the expected squared value is two. The selected pulse profiles are neither uniform nor independent of the fitted ephemeris. No significance level is assigned. Summary strengths and detector agreements in [exposure.csv](exposure.csv) refer to all scheduled component measurements. The two panel rows differ in the final retained packet and photon counts. An unsupported panel produces no sky or sensitivity row.

The [study](study.py) uses the sign of $\sin S$ and reports the less favorable arm for thresholded moments. Cross-arm agreement is a paired outcome. For angular noise independent across reads with equal variances within each channel, the unwrapped variance contribution is $14\sigma_q^2+6\sigma_p^2$. Multiplying a measured fundamental angle by three also multiplies its unwrapped variance by nine. The findings use the actual circular residuals without a Gaussian approximation. A quarter joint accuracy would follow from two independent fair guesses. Shared errors make that an unsuitable universal baseline.

The [implementation lock](plan.json) covers the study and its declared inputs before extraction. No external timestamp is implied. The [offline verifier](verify.py) reconstructs the comparisons by complex multiplication and explicit forward trajectories with arbitrary initial state, drive and independently moving axes. Its raw mode also translates individual slot-2 photons, wraps their phases and recomputes both reference harmonics. All measured scores remain conditional on the fixed spin ephemerides.
