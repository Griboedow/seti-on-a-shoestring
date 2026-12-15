# Does an optical third harmonic add a useful phase reference?

## Known observations and new prediction

The [negative phase return](https://doi.org/10.1134/S1063784210120017) and [X-ray comparison](../harmonic_pump/protocol.md) motivate a test of the same three-read identity on independent optical data. The [stellar timing study](../stellar_timing/README.md) tested intervals on three other stars. A repository and literature search found no matching optical test on these targets. Public object identifiers, metadata, FITS headers and published periods and amplitudes are known. No light-curve array was examined here before this plan.

* **CY Aqr**, TIC 422412568. [Lian, Niu and Xue, Table 1](https://arxiv.org/pdf/2504.14189#page=3) measure 212 and 39 mmag at the fundamental and third harmonic in TESS sector 56. Use 16.383116 cycles/day and TESS sectors 42, 56, 70 in order. Other modes and changing light-travel time are ordinary alternatives.
* **HW Vir**, EPIC 228755638. [Baran et al., Fig. 1 and primary ephemeris](https://doi.org/10.1093/mnras/sty2473) show unequal eclipses, irradiation, much weaker pulsations and a stable orbital period over K2 campaign 10. Adopt 0.1167194848 d. Use C102 after six days of settling. Split the remaining header time span into three equal observation windows separated by two 1-day gaps. These are disjoint intervals of one campaign, not independent observing seasons. K2 roll and thruster firings near 5.9 h are important confounders.
* **KIC 10975348** is a fainter stress test. [Table 2](https://arxiv.org/pdf/2011.09091#page=14) gives 269 and 44 mmag at the fundamental and third harmonic. Use 10.231899 cycles/day, Kepler SC Q14.3, Q15.3 and Q16.3. Extra weak modes and photon noise can dominate individual phases.

Freeze all rules before observing any array. A is descriptive, then lock the A outputs before computing B and C. No fitted ephemeris or trained phase offset. Published periods include some of the same observations. Use three independently dated products for each pulsator. For HW Vir read only the scheduled window during each stage of the analysis.

Predict ≥32 structurally usable packets in each later interval. For both later intervals on **each** of CY Aqr and HW Vir predict mean cosine agreement ≥0.95 on third-harmonic phases between disjoint samples, and ≥90% joint recovery of a planted π/32 command on supported packets, with less than 8 percentage points improvement over the ordinary clock. Predict lower third-harmonic agreement for KIC 10975348 than for CY Aqr in each later interval. Report unsupported comparisons as unavailable. Test the positive source and useful-reference criteria below on every target, without replacing an unsuccessful target. No random payload or external pump is known here.

## Extracting phases

Use the [seven fixed light curves](sources.json). Read TDB barycentric TIME and the SAP quality flags (TESS QUALITY). Use zero flags, finite times and finite flux and positive finite flux errors. Analyze SAP as primary, PDCSAP as a check on the same exposures with its own validity mask. For each stage begin cycles exactly at its header-defined left boundary. Discard partial trailing cycles. Schedule disjoint packets at cycles 0, 4, 8, … including those lost to gaps. Do not join packets across files, gaps or windows.

Split actual FITS row numbers by parity before removing any bad data. Both disjoint arms must cover a cycle. At 200 s TESS cadence only about 26 samples span a full pulse, so the four-way detector split of the X-ray study would undersample the waveform. Instead fit the fundamental q and third harmonic p **jointly in each arm**. Their noise may covary. The arms share timing, astrophysical fluctuations and instrumental artifacts.

Fit an intercept and all sine and cosine pairs through h = 5 for CY Aqr, 16 for the sharper HW Vir eclipses and 7 for KIC 10975348. Frequencies are fixed integer multiples of the adopted fundamental. Use inverse-variance weighted least squares at actual times with exposure-averaged basis functions (sinc attenuation using header TIMEDEL as a rectangular integration proxy). Define the complex coefficient as cosine plus i times sine, so a delayed profile advances the harmonic angle. No flux clipping, magnitude conversion or time interpolation.

Require at least 2h+2 samples and 80% of the nominal samples per arm per cycle. Maximum circular sample gap is min(0.20 cycles, 6.5 nominal exposure spacings). Require a weighted design condition number below 10⁴ and nonzero harmonic coefficients. Keep a second panel requiring phase standard errors ≤1/3 rad on both harmonics in both arms in all four slots. Propagate the sine/cosine coefficient covariance through atan2 and scale variances by max(1, reduced χ²). These estimates are diagnostics under the fitted model. Compare to empirical agreement between arms. Count runs of consecutive valid cycles and report longest run.

## Comparison and controls

For four cycles use

    R = 2q₀ − 3q₁ + q₃      H = p₁ − 2p₂ + p₃      S = R − H
    H₁ = 3(q₁ − 2q₂ + q₃)   r = p − 3q
    S = −2Δ³q₀ − Δ²r₁.

The third-harmonic receiver never reads q₂. The ordinary-clock comparison uses q₂ from the same reference exposures. Report R alone as an ideal constant-drive benchmark. For a law qⱼ₊₁ = −2(qⱼ+dⱼ)+c+pⱼ₊₁, only d₁ = ±δ is nonzero and S = 4d₁. Independent affine drifts in q and p cancel. A rigid pulse train has constant r and both corrected contrasts reduce to −2Δ³q₀. Optical intensity harmonic phase is distinct from the optical field phase. A harmonic in the light curve does not establish a driving mechanism.

Require all four cycles in both arms. Within each panel use runs of at least two consecutive accepted packets. Cyclically substitute the next reference packet in each run, never crossing a rejected packet. Require ≥32 retained packets per interval for a decision. Record both arms' mean cosine advantage of the matched reference over substitution. For an unmodified candidate demand ≥0.10 advantage in each arm, mean cos(2S) ≥0.4, |mean cos(4S)| ≤0.35 and minority sign ≥0.20 in each arm, and agreement ≥0.80 between the signs of sin S (zero positive). Neither the shifted third harmonic nor matched H₁ may pass the sign criteria. Require these gates in B and C of the same target. Use the structural SAP panel for decisions. Other panels are sensitivity checks only.

Test both signs of δ=π/32 and π/16 on every retained packet. Add ±4δ to each contrast, preserving the measurement noise, then ask for both arms correct together. Report conditional and scheduled recovery, charging every missing packet. A useful reference requires ≥90% joint recovery at π/32 and ≥8 percentage points over H₁ on both later intervals of one source. Also test a rigid translation of slot 2 alone by ±2δ/3. It adds ±4δ to both corrected contrasts. For a physical waveform check shift the common Fourier fit to slot 2 by this amount, add the flux difference to the observations and retain measured residuals. Use the exact linear projection of this addition onto each fit and verify by explicit flux-level refits. This tests measurement ambiguity, without assigning control of a star.

Report descriptive 95% percentile intervals for conditional joint recovery and the paired gain over H₁ from 4,096 resamples of occupied blocks of eight scheduled packets, resampling whole blocks with replacement, PCG64 seed 76013 reset per panel, requiring at least four occupied blocks. This measures sensitivity to the available segments only. It does not account for a common systematic or establish independent trials. Check the algebra, summary counts and digests offline and enable a full raw replay. No threshold adjustment after A.
