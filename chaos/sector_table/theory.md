# Periodic sector waveforms and the arrow of time

## Exact periodic solutions

Use $Z_j=\exp(iM\theta_j)$, with known order and clock. Suppose $Z_j^2\overline{Z}_{j+1}=\exp(iX)$ for a fixed phase $X$. Set $V_j=Z_j\exp(-iX)$. Then $V_{j+1}=V_j^2$. Consequently **every** exact solution repeating after $L$ ticks has the form

$$
\theta_j=\frac{X+2\pi(k_j+u_j)}M,\qquad
u_j=\frac{a2^j\bmod q}{q},\qquad q\mid 2^L-1,\qquad k_{j+L}=k_j\bmod M.
$$

Indeed $V_0^{2^L-1}=1$. Conversely the formula gives a periodic solution for any label word. Reduce $a/q$ to lowest terms. Its fractional orbit has length the multiplicative order of 2 modulo $q$, with length one for 0. The whole table may be longer. The differential label word $\delta_j=k_{j+1}-k_j\bmod M$ can be specified directly. It closes precisely when $\sum_{j=0}^{L-1}\delta_j=0\bmod M$, after which one starting label determines the table. With identical noiseless measurements up to fixed offsets, the two sets agree on every change. If the largest change probability is at most 0.75, the product-of-marginals agreement is also at most 0.75. This clears the 0.15 excess requirement.

The arithmetic also covers an exact affine axis $X_j=X_0+bj$. In that case the one-step phase is $X_j-b$. Periodicity of this product requires $Lb=2\pi d$ for an integer $d$. Removing the axis gives the same periodic fractions. The closure condition becomes $k_{j+L}=k_j-d\bmod M$, or $\sum\delta_j=-d\bmod M$. A local estimate of the changing axis need not recover that lift. The tests below use the fixed-axis case, which both causal predictors track exactly in the ideal forward direction.

## What reversal measures

For a complete fractional cycle write $A_r=\langle V_j^r\rangle$. Doubling permutes the entries, so $A_1=A_2=A_4$. The forward dispersion statistic is $|A_1|$. On reversing time the one-step product after removing the constant phase is $V_j^2\overline V_{j-1}=V_{j-1}^3$. The corresponding two-step product is $V_j^4\overline V_{j-2}=V_{j-2}^{15}$. Their means are $A_3$ and $A_{15}$. A forecast based on the complete-cycle first mean therefore gives

$$
P_1=|A_3|,\qquad P_2=\Re\{A_{15}\exp(-3i\arg A_3)\}.
$$

These predictions apply to the steady 40-cell and split 20-cell windows when they each cover complete cycles of the *reverse first product* at equal weights and $A_3\ne0$. They are whole-cycle diagnostics otherwise. A zero mean supplies no phase. Partial windows, noise, missing cells and uneven weights require the actual tracker. The [orbit table](orbits.csv) lists every cycle of least period through six once, up to rotation.

* Lengths 1, 2 and 3 have forward widths $1,1/2,\sqrt2/3$. Length four gives $1/4$ on the four nontrivial fifth roots and $1/2$ on the two primitive fifteenth-root cycles. These values follow by summing the roots, or by expanding the squared magnitude and grouping equal differences of exponents.
* The shortest strict margin below 0.25 occurs at length five. With $a/q=3/31$ the width is 0.19143. Reversal gives 0.43758 on the first projection but **−0.18905** on the second. The first projection alone misses this distinction. The [verifier](verify.py) certifies the strict inequalities by rational Taylor bounds as well as a direct calculation. This minimum concerns exact forward products at the asymptotic width threshold. Short, lightly exposed intervals have a looser threshold.
* At $1/11$ the ten entries run through all nontrivial eleventh roots. The powers 1, 3 and 15 permute that set. All three means are −0.1. Both reverse projections equal 0.1.

## Six cells with two different labels for the same angle

For $a/q=1/9$ the residues are $1,2,4,8,7,5$. Their exponentials sum to zero. On reversal both products alternate between the conjugate primitive cube roots, with mean $-1/2$. Every complete even window estimates a phase shifted by $\pi$. Each reverse projection is $+1/2$, and the shifted residual still has vanishing first, second and fourth moments. **Neither direction fails an ideal angular gate.**

In original time order, the labels inferred on reversal are therefore

$$
k'_j=k_j+\lfloor u_j-1/2\rfloor=k_j-\mathbf1\{u_j<1/2\}\pmod M
$$

up to a common shift. Reverse the order and negate the changes when counting them. At $M=2$ this relabeling flips the first three bits of each six-cell word. With no noise a cyclic binary word has 0, 2, 4 or 6 transitions. Exactly 2 or 4 clear the largest-change gate. Only the two constant and two alternating words fail. Applying the same argument to the relabeled words excludes four *different* originals in reverse. The four forward-only words in the prescribed fractional alignment are 111000, 000111, 010010 and 101101. Thus 56 words pass both ways. Independent fair labels remain independent fair labels under the fixed flips, making rejection by the reverse veto likely even with fresh information.

For 111000 the centered values of $9(\theta_j-\pi)/\pi$ are $1,2,4,-1,-2,-4$. One continuous realization is exactly

$$
\theta(t)=\pi+\frac{\pi}{9}\left[2\sqrt3\sin(\pi t/3)+\cos(\pi t)\right].
$$

Sampling at integer $t$ gives the six angles without a symbol source or an expanding oscillator. The third harmonic is at the sampling Nyquist frequency. The relative phase, sampling origin and exposure matter. A finite integration observes the argument of a complex average. Averaging the angle itself would describe a different instrument. The [fixed integration test](protocol.md) assumes a constant input amplitude and a rectangular exposure.

## A separate test for short repeats of the full angle

A powered-phase lag check confuses a periodic reference with a repeating message. Instead compare the original angles. At each lag $d=1,\ldots,10$, in each band require

$$
T_d=\frac{\sum_j w_{j,d}\cos(\theta_{j+d}-\theta_j)}{\sum_j w_{j,d}}\ge0.80 .
$$

Use the late interval and the smaller endpoint weight, with effective count $N_{\rm eff}\ge32$. A fixed table at its own lag gives 1 without noise or drift. A smooth source may also have large $T_d$.

For independent fair binary labels, condition on label-independent fractions, additive angular errors, weights and cut. Each cosine is a fixed factor of magnitude at most one times $(-1)^{k_{j+d}-k_j}$. For a fixed lag the observed edges form a forest of chains, even after deleting edges for missing samples. The label at each chain root and all its edge differences specify all labels uniquely. Hence the edge signs are independent and fair, including when pairs share a tick. The inequality $\cosh x\le\exp(x^2/2)$ and exponential Markov give

$$
\Pr(T_d\ge0.80)\le\exp(-0.80^2 N_{\rm eff}/2).
$$

Requiring both bands at a common lag can only decrease this single-band bound. A union bound over ten lags gives at most $10\exp(-10.24)<0.000358$ per record. Independence between bands or lags is unnecessary. This bounds a repeat flag under the stated fresh-label model before tracker selection. Correlated payloads, angle-dependent selection and natural signals need a separate model. Longer tables, changing reference phases and noninteger periods can evade this finite test.
