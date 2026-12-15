# Causal bounds for an unmarked sector reference

## Observations and loss

The sender chooses arbitrary unknown labels $k_j\in\{0,\ldots,M-1\}$. Its unknown fractional state evolves as $u_{j+1}=2u_j\bmod 1$. The order $M\ge2$ and the native clock are given. Let

$$
\theta_j=\alpha_j+\frac{2\pi}{M}(k_j+u_j)\pmod{2\pi},
\qquad X_j=M\alpha_j,\qquad Y_j=M\theta_j.
$$

Put bounds on a real lift of the scaled reference. Write $s_j=X_j-X_{j-1}$, $|s_j|\le S$ and $|s_j-s_{j-1}|\le C$, with either bound allowed to be infinite. At least one must be finite. There is no bound on the absolute offset. In the absence of noise the two product phases satisfy

$$
D_j=2Y_j-Y_{j+1}=2X_j-X_{j+1},\qquad
E_j=4Y_j-Y_{j+2}=4X_j-X_{j+2}\pmod{2\pi}.
$$

The observation cut is just after raw sample 0. Forecast $X_h,D_h,E_h$ separately for integer $h\ge1$. The last three raw samples are available, and we allow any earlier history. A deterministic estimator sees all the past angles and no pilot, labels or future samples. For each target minimize the worst possible shortest angular distance between forecast and truth. This is a global worst case over feasible histories and continuations. A particular history could be easier.

## Theorem with both speed and curvature bounds

For $0\le i\le h$ define

$$
W_i=\min(S,(i+2)C),\quad m_i=\mathbf{1}\{(i+2)C<S\},\quad
A=2W_0+\sum_{i=1}^{h-1}W_i,\quad K=2m_0+\sum_{i=1}^{h-1}m_i .
$$

Put $B=D_{-1}$ and $r=D_{-1}-D_{-2}$. The exact minimax radii are $\min(\pi,R)$ for the following rows.

| Target | Forecast | Uncapped half-width $R$ |
|---|---|---|
| $X_h$ | $B+(K+m_h)r$ | $A+W_h$ |
| $D_h$ | $B+Kr$ | $A+\min(C,2S)$ |
| $E_h$ | $3B+(3K+m_h)r$ | $3A+W_h+\min(C,2S)+\min(2C,2S)$ |

All coefficients of the observed phases are integers. No choice of branch for $B$ or $r$ affects a forecast on the circle. A tie uses the smaller coefficient to reduce read noise.

### Upper bound

Use the true real representatives to do the algebra. Since $B=X_0-2s_0$ and $r=2s_{-1}-s_0$, the difference between $r$ and $s_0$ has magnitude at most $2C$. Consequently $|s_i-m_i r|\le W_i$ by choosing either the speed bound or the extrapolated curvature bound.

Write $P=2s_0+\sum_{i=1}^{h-1}s_i$. Then $|P-Kr|\le A$ and

$$
\begin{aligned}
X_h &= B+P+s_h,\\
D_h &= B+P+(s_h-s_{h+1}),\\
E_h &= 3B+3P+s_h+(s_h-s_{h+1})+(s_h-s_{h+2}).
\end{aligned}
$$

The two terminal differences have magnitudes at most $\min(C,2S)$ and $\min(2C,2S)$. The triangle inequality gives the table. Circular loss is always at most $\pi$.

### Matching lower bound from identical raw observations

Start with $X_j=2^{j+1}W_0$ for all $j\le0$. Thus $s_j=2^j W_0$ and the latest curvature is $W_0/2\le C$. Every past product $D_j$ with $j<0$ is zero. Continue with $s_i=W_i$ through $h$, then take

$$
s_{h+\ell}=\max(-S,W_h-\ell C),\qquad \ell=1,2.
$$

The continuation obeys both bounds. Each terminal difference attains $\min(\ell C,2S)$, since either $W_h=S$ or $W_h=(h+2)C\ge2C$. All the other contributions have their positive extreme as well. The three target lifts are exactly their respective $R$ values. Scaling the whole reference by any $\lambda\in[-1,1]$ preserves feasibility and gives targets $\lambda R$.

The original raw angles could in principle contain more than their products. To show that they do not resolve this example, take any baseline labels and doubling fractions with zero reference. For each scaled alternative let $a_j=\lambda X_j/(2\pi)$ on the past, where $X$ denotes the unscaled construction. Replace

$$
u_j\longmapsto (u_j-a_j)\bmod1,\qquad
k_j\longmapsto k_j+\lfloor u_j-a_j\rfloor\bmod M .
$$

Because $a_{j+1}=2a_j$ up to the observation cut, the new fractions obey the same doubling law. The integer carry makes **every raw angle identical**. Continue the fractional state by doubling from the cut and choose any future labels.

For fixed observations, the attainable targets therefore contain the image of the full interval $[-R,R]$ on the circle. For $R<\pi$ this closed arc has length $2R$ and needs a circular ball of radius at least $R$. For $R\ge\pi$ it covers the circle. Using just the two endpoints would give an incorrect lower bound for wide arcs. This proves sharpness for every deterministic causal estimator, even one given an arbitrarily long past.

## Special cases and interpretation

With curvature alone, $K=h+1$, $m_h=1$. The three radii before clipping become

$$
R_X=C(h^2+5h+8)/2,\quad R_D=C(h^2+3h+6)/2,\quad
R_E=C(3h^2+11h+22)/2.
$$

With speed alone the forecasts are $B,B,3B$ and the widths are $(h+2)S,(h+3)S,(3h+8)S$. In particular the best worst-case filter can ignore the older edge if changing the rate freely is allowed. At zero curvature the true reference is affine and all three forecasts are exact. At every horizon the stated forecasts obey $\widehat X_h=\widehat D_{h+1}$ and $\widehat E_h=2\widehat D_h+\widehat D_{h+1}$ from the same observation cut. The true $X_h$ differs from $D_{h+1}$ by $s_{h+2}-s_{h+1}$.

A gap of $g$ whole ticks between the last raw observation and the tested start gives $h=g+1$. If an endpoint of either historical difference is absent, move the cut back to the last available triple and increase $h$, or declare the forecast unavailable. With an irregular history the lower-bound construction still applies. The stated upper bound uses a complete triple. See [noise, gaps and alternatives](limits.md) for what this does and does not guarantee about labels.
