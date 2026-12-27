# When does the comparison start subtracting the event?

27 December 2026, 13:25 UTC. **A simulation on the same variable stars.** The [paired analysis](findings.md) used 13 observed centers and 92 shifted times. We have seen the short and long scores, the equal-size check and the original single-exposure sensitivity. Before simulating a dimming across multiple images, lock this diagnostic.

## Prior evidence

[Hippke et al., Wōtan](https://arxiv.org/abs/1906.00966) benchmarked detrending windows for shallow transit searches in Kepler, K2 and TESS. Loss of signal during detrending is an established problem. Our [earlier injections](../sky/frames.md) changed only the central exposure. They cannot show the effect of dimming the reference images too. We checked the [same aliases, existing classifications and nearby variables](plan.md), earlier injection studies here and the [equal-size experiment](equal.md). This is a measurement of one pipeline's response at already selected comparison stars. It cannot discover a new object.

## Test

1. Use every jointly usable shifted control from [the paired table](equal.csv), no original Gaia centers. Keep all 16 stars and 92 times. At each time independently inject a trapezoid with full duration 1, 2, 4, 6, 8, 12, 24 or 48 hours. Ingress and egress each take one quarter of the duration. Peak missing flux is the original Gaia-based rate with a 0.9-pixel Gaussian. Integrate analytically over each 30-minute frame and subtract from all retained pixels, including both reference windows. Keep the original errors and quality masks. No other events are inserted at the same time.
2. First center the trapezoid at the predicted instant. Separately put its midpoint one quarter-duration **after** the prediction, so the requested instant is at the end of ingress. Include an unmodified trial for each control.
3. Refit the sky and the image in each window. Require the exact common endpoint of [the original protocol](plan.md). Keep the 92 trials per duration and placement as the denominator, counting an unsuccessful fit as no recovery. Check zero injections against the original controls.
4. Predict that centered one-hour events will pass in at least half the tests with each method. At eight hours expect the distant references to recover at least 40 more cases than nearby ones. At 48 hours expect fewer long-window recoveries than at eight hours. Report all durations and the number of stars helped. The duration grid and phase offsets are illustrative. No interpolation to a universal cutoff or extrapolation to shallow sources.
