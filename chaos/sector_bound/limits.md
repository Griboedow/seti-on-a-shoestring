# Read noise, local tracking and label continuity

## Noise cost of a short extrapolator

The [minimax result](proof.md) assumes noiseless data. Suppose each raw angle now has independent zero-mean Gaussian read error with variance $\sigma^2$. The noise in $Y=M\theta$ has variance $v=M^2\sigma^2$. For a forecast $pD_{-1}-qD_{-2}$ the noise coefficients at ticks $-2,-1,0$ are $(-2q,2p+q,-p)$. Its variance is

$$
V=(5p^2+4pq+5q^2)v .
$$

The reference $X_h$ is latent. A comparison against the future measured $D_h$ adds $5v$ and a comparison against $E_h$ adds $17v$ because all forecast inputs precede the target. For deterministic angular bias $b$ and total residual variance $W$, the expected cosine is $\cos(b)\exp(-W/2)$. Integer coefficients make this exact even for wrapped measurements. Under bounded scaled read errors of magnitude at most $\eta$, add $(3p+3q)\eta$ to the noiseless radius for the forecast itself and another $3\eta$ or $5\eta$ for a measured product. This last guarantee is an upper bound.

At $h=1$ with curvature alone, the three variance factors are $173,94,1042$. For $M=4$ and one degree rms per raw angle, the zero-bias mean cosines are 0.656, 0.795 and 0.079. The new measurements alone limit the two product means to $\exp(-5v/2)$ and $\exp(-17v/2)$ even if a predictor knows the true future reference. Short extrapolation can cost much more.

Two successive $D$ errors have covariance $-2v$. With heteroscedastic independent errors the diagonal becomes $4v_j+v_{j+1}$ and the adjacent entry $-2v_{j+1}$. These give the covariance for a local linear fit when the phase lift is reliable. The product identity $E_j=2D_j+D_{j+1}$ holds for **all** raw measurements, including pure noise. Two successful projections are dependent. Updating the fit with either evaluated endpoint would invalidate the causal interpretation.

## A trailing constant estimate

For a fixed nonnegative window let $\widehat B=\arg\sum_{i\ge1}w_i\exp(iD_{-i})$. Missing pairs have zero weight and retain their original indices. Predict $X_h,D_h,E_h$ by $\widehat B,\widehat B,3\widehat B$. If $X_j=a+bj$, let $\phi=\arg\sum_i w_i\exp(-ibi)$. When that sum is nonzero, the exact noiseless errors, truth minus forecast, are

$$
(h+1)b-\phi,\qquad hb-\phi,\qquad (3h+1)b-3\phi\pmod{2\pi}.
$$

With equal weights from 1 through $L$ in the central lobe $|b|<2\pi/L$, $\phi=-b(L+1)/2$. At horizon one the two product errors are $b(L+3)/2$ and $b(3L+11)/2$. A longer window reduces read noise while increasing lag. At zero slope the ordinary unwrapped mean has variance $(L+4)v/L^2$, from the two endpoint coefficients 2 and −1 and $L-1$ internal coefficients 1. This is also the leading small-noise variance of the circular mean. Near a zero of the window response that approximation is unsafe. A vanishing resultant supplies no angle.

## What survives a gap?

The scaled reference is observed at best modulo $2\pi$. Even an exact lift up to a constant leaves $M$ cyclic label conventions. When an unrestricted linear rate is allowed,

$$
X_j\mapsto X_j+2\pi(a+bj),\qquad k_j\mapsto k_j-a-bj\bmod M
$$

for integer $a,b$ preserves every angle and the curvature. Rate restrictions can exclude some choices. With a known reference modulo one sector on every tick, estimated to circular error at most $\eta_X$, the condition $C+4\eta_X<\pi$ makes its **noisy second differences** unambiguous in the principal interval. Integrating them leaves a constant and a linear integer-turn choice. A sector decision can still cross a boundary. A sufficient condition for a correct label in a chosen lift is that the true fractional position in scaled radians lies farther from either edge than the combined axis and read errors.

For two available axis estimates $L$ native ticks apart, suppose the last backward rate in the selected lift has error at most $\epsilon_s$. Predict the new axis by extending that rate. The nearest branch of the next noisy estimate is guaranteed to be correct if

$$
2\eta_X+L\epsilon_s+C L(L+1)/2<\pi .
$$

The terms pay for both endpoints, the initial rate error and accumulated curvature. At equality opposite half-turns may tie. If this condition fails the bound alone cannot certify continuity. Do not silently join label streams after reacquiring local orientation. The same issue arises if each frequency band chooses its own lift. See [Itoh on phase differences](https://doi.org/10.1364/AO.21.002470), [McKilliam et al. on polynomial phase](https://arxiv.org/abs/1211.0374) and the [earlier label analysis](../sector_reference/limits.md).

## Regular alternatives

Consider $\theta_j=(2\pi/M)(1+1/31)j$ with $M=4$. This is an ordinary tone. Choose the continuous lift $X_j=2\pi j/31$. The sector labels cycle as $j\bmod M$ and the fraction is zero. The affine forecasts of both products are exact. Over a whole number of 31-tick cycles, harmonics 1, 2 and 4 of $\exp(iM\theta)$ all average to zero. After removing the forecast axis the fraction is constant, so a dispersion check on the corrected phase rejects this particular imitation.

A six-state clock survives that check. Use fractions $(2^j\bmod 9)/9$, a deterministic label counter advancing every six ticks and the same affine reference. The residues are the six units modulo 9. Doubling permutes them, and their complex exponentials sum to zero by subtracting the three cube roots of unity from the nine ninth roots. The corrected first, second and fourth harmonics all vanish over complete cycles. A complete waveform can be tabulated periodically. Exact product forecasts and broad corrected angles therefore do not identify an expanding physical mechanism, fresh information or a transmitter.
