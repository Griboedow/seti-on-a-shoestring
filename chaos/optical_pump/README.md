# Can a star's third brightness harmonic supply the drive phase?

**CY Aqr gave 351 correct joint decisions in 352 synthetic sign trials on the two later visits. The ordinary pulse clock gave exactly the same count.** Neither pulsator passed the search on unmodified light. HW Vir had too few consecutive packets for a decision.

We tested [CY Aqr](https://arxiv.org/pdf/2504.14189#page=3), [HW Vir](https://doi.org/10.1093/mnras/sty2473) and [KIC 10975348](https://arxiv.org/pdf/2011.09091#page=14). The phases here belong to periodic changes in **brightness**. They do not measure the optical field phase or establish a physical pump. All imposed signs were synthetic.

## What was measured

Each packet spans four cycles. We fit simultaneous harmonics to alternating exposures in two disjoint arms. The fundamental phase q at cycle 2 is withheld from the third-harmonic receiver. With p the phase at triple the fundamental frequency, it uses

    S = 2q₀ − 3q₁ + q₃ − (p₁ − 2p₂ + p₃).

A [negative-doubling return](../harmonic_pump/protocol.md) predicts S = ±4δ for a single ±δ command. We tested δ = 5.625°. The ordinary comparator substitutes 3q for p on the same samples. For a translated pulse, p − 3q is constant and both statistics become −2 times the third finite difference of q. **Delaying cycle 2 alone by 3.75° can therefore imitate the 22.5° response.** Applying the shift to a common fitted waveform and retaining the observed residuals also gave 351/352 on CY Aqr and 228/248 on KIC 10975348.

| Later interval | Used / scheduled packets | Longest run of valid cycles | Third-harmonic joint hits | Ordinary clock hits | Third hits per scheduled sign |
|---|---:|---:|---:|---:|---:|
| CY Aqr S56 | 102 / 114 | 116 | 203 / 204 | 203 / 204 | 89.0% |
| CY Aqr S70 | 74 / 104 | 90 | 148 / 148 | 148 / 148 | 71.2% |
| HW Vir middle | 24 / 43 | 16 | 48 / 48 | 48 / 48 | 55.8% |
| HW Vir last | 21 / 43 | 17 | 42 / 42 | 42 / 42 | 48.8% |
| KIC 10975348 Q15.3 | 71 / 89 | 30 | 136 / 142 | 142 / 142 | 76.4% |
| KIC 10975348 Q16.3 | 53 / 81 | 30 | 93 / 106 | 105 / 106 | 57.4% |

Both signs were tried on every retained packet. A hit requires both arms to be correct. The last column charges missing packets. HW Vir's two separated intervals of one K2 campaign each fell below the required 32 packets. Its apparent perfect recovery on retained trials is descriptive only.

## Predictions and uncertainty

* **Brightness clock.** The third-harmonic phase agreement between arms, measured as mean cosine, was 0.9979 and 0.9970 on CY Aqr and lower at 0.9921 and 0.9907 on the fainter KIC star. CY Aqr passed the predicted 90% conditional recovery. No supported interval showed the required eight-point improvement over the ordinary clock.
* **Unmodified light.** In all four supported later intervals, substituting the next third-harmonic packet changed mean cosine by less than 0.005 in either arm. The prediction required a matched advantage of 0.10. The absolute mean cos(4S) in the worse arm was at least 0.66 against a ceiling of 0.35. Neither the stricter phase-error panel nor pipeline-corrected flux produced a candidate.
* **Uncertainty.** Resampling eight-packet blocks gave 95% intervals of 98.5–100% and 100–100% for CY Aqr's conditional recovery. The paired advantage over the clock was zero in each resample. For KIC 10975348 the advantage was negative, with intervals of −7.5 to −1.4 and −18.0 to −4.7 percentage points. These intervals reflect only the available segments. Identical counts cannot bound unobserved failure modes. Both estimates share observations, and within each arm q and p can share noise.

## Reproduce

The [protocol](protocol.md) and [analysis code](method.json) preceded the array reduction. We locked the [first intervals](forecast.json) before the [B](B_results.json) and [C](C_results.json) reductions. Run `python -B verify.py` with NumPy for offline checks on the stored coefficients. Add `--fetch` with Astropy and requests to download missing [NASA Kepler, K2 and TESS light curves](sources.json) from MAST and replay all flux fits. Use `--raw` for cached FITS. The full check refits both rigidly shifted waveforms in both arms. Individual hashes and time ranges appear in [A](A_sources.json), [B](B_sources.json) and [C](C_sources.json). For TESS sectors 56 and 70 we used the [TESS-SPOC full-frame light curves](https://archive.stsci.edu/hlsp/tess-spoc).
