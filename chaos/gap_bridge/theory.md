# What the three retained phases determine

All equalities between angles are modulo $2\pi$. Write $t=4k$, $d_k=\delta s_k$ with $\delta=\pi/32$ and $s_k\in\{-1,+1\}$. The [earlier four-read model](../kick_reference/negative.md) applies $u_{t+1}=d_k$ and zero elsewhere. Its return and observation equations are

$$
x_{j+1}=-2(x_j+u_j)+c+\gamma j,\qquad
q_j=x_j+\alpha+\beta j+\epsilon_j.
$$

Each band can have its own affine readout. Absorb the unknown intercept and slope into $C_j=c+3\alpha+\beta+\mu j$ with $\mu=\gamma+3\beta$. The edge phase is

$$
E_j=2q_j+q_{j+1}=C_j-2u_j+2\epsilon_j+\epsilon_{j+1}.
$$

## Exact completion on one contiguous run

With zero errors and slot 2 missing, the following are **necessary and sufficient** for a completion obeying this return with some affine drive in the observed coordinates. Take a run of at least two consecutive packets. Require

$$
R_k=2q_t-3q_{t+1}+q_{t+3}\in\{-4\delta,+4\delta\}
$$

in every packet and a common $\mu$ on every adjacent pair with

$$
B_k=E_{t+4}-E_{t+3}=\mu,\qquad
F_k=E_{t+3}-E_t=3\mu.
$$

Necessity follows because the three edges are all free of input, and the second difference of the drive vanishes in $R_k$. Conversely $B_k+F_k=4\mu$ fixes $E_t$ at every packet start from its first value. Extend this progression one tick at a time as $C_j$. Then $F_k$ fixes $E_{t+3}=C_{t+3}$ at each boundary. Choose the unique sign from $R_k$ and fill the gap with

$$
\widehat q_{t+2}=-2(q_{t+1}+d_k)+C_{t+1}.
$$

The next predicted phase is $4q_{t+1}+4d_k-2C_{t+1}+C_{t+2}=3q_{t+1}-2q_t+4d_k=q_{t+3}$. The free boundary edge gives the following initial phase. This proves existence and fixes each missing phase. The measured slope combines drive and readout. Neither term is separately identified.

The result concerns individual tracks and exact equalities. The [receiver](receiver.py) uses averages, thresholds and band agreement. It checks adjacent pairs without forcing a common edge intercept across separate connected runs. Passing these tests is weaker than a global completion. Independent resets make the boundary edge random even when every local displacement is exact.

## Why test dispersion as well as consistency?

Set $A_k=q_{t+1}-q_t$. For an ideal uniform initial state $x_0$, fix the input, offsets, noise and retained indices independently of $x_0$. Then $A_k=-3\cdot16^k x_0+a_k$, with $a_k$ fixed. For any positive lag $L$, nonzero integer harmonic $h$ and fixed set $S$ of $N$ distinct starts, let

$$
Z_{L,h}=\frac1N\sum_{k\in S}\exp\{ih(A_{k+L}-A_k)\}.
$$

The frequencies $-3h(16^L-1)16^k$ are distinct nonzero integers. Integrating over $x_0$ kills each term and each off-diagonal product in the squared magnitude. Thus $\mathbb E Z_{L,h}=0$ and $\mathbb E|Z_{L,h}|^2=1/N$, **even for overlapping pairs**. The same proof applies to the mean of $\exp(iA_k)$. In each case $\Pr(|Z|\ge r)\le 1/(Nr^2)$. This bound concerns rejection of an ideal model. It gives no false-alarm probability for real observations, state-dependent visibility or a finite physical oscillator.

A passive rotation with rate $v$ and a doubled kick $-2d_k$ immediately after slot 0 produces exactly the same $R_k$. But $A_k=\beta+v-2d_k$, so $|\langle e^{iA}\rangle|\ge\cos(2\delta)$ and $\Re Z_{L,1}\ge\cos(4\delta)$ for any sign mixture. Meanwhile $B_k=3(\beta+v)-2d_{k+1}$ can look coherent. For positive fraction $p$ among the following commands the magnitude is $\sqrt{1-4p(1-p)\sin^2(2\delta)}$.

A stronger imitation uses predetermined rotations $v_k$ on the first three transitions, the same early doubled kick, and $-v_{k+1}/2$ on the last transition. Direct substitution gives

$$
A_k=\beta+v_k-2d_k,\quad B_k=3\beta-2d_{k+1},\quad
F_k=9\beta+8v_k-v_{k+1}/2-4d_k .
$$

The prescribed quadratic sequence modulo 31 disperses $A$ while keeping $B$ concentrated. Its $F$ exposes the varying rate. This is a unit-gain isometry with extra scheduled steering and twice the input displacement. No energy comparison follows. A fully programmable rotation can output any stored phase trace by applying consecutive differences.

## How fresh signs can hide a short carrier

With constant drive the packet return is $x_{t+4}=16x_t-8d_k-5c$. Because $16\cdot8\delta=4\pi$, only the immediately preceding kick still affects the initial phase modulo a turn. Relative to the unforced orbit, $A_k$ shifts by $24d_{k-1}$ for $k\ge1$. Both signs give $\exp(4i\cdot24d_{k-1})=-1$. At an exact repeat lag of the unforced slopes the fourth harmonic of their differences is therefore one, apart from the first packet without a preceding kick. This cancellation depends on the specified $\delta$.

The two rational seeds in the [protocol](protocol.md) use $c=0$ and exploit $16^2\equiv1\pmod{255}$ and $16^{31}\equiv1\pmod{2^{31}-1}$. These tests target only those recurrence lags. A nonrepeating carrier with deterministic alternating commands can satisfy every condition. None of the statistics measures the entropy rate of the command stream.

## Occasional slot 2 and noise

The additional curvature $Q_k=q_{t+1}-2q_{t+2}+q_{t+3}$ vanishes for either passive schedule. For a noiseless doubler it equals $9q_{t+1}+8d_k-4C_{t+1}+C_{t+2}$, uniform under the ideal initial-state assumption. A distinct cancellation is

$$
J_k=R_k+2(2q_{t+1}-3q_{t+2}+q_{t+4})=0.
$$

The second displacement is $-2d_k$. The ordinary passive model yields $J_k=4d_k$. A constant shift of every slot 2 by any multiple of $\pi/3$ leaves $J$ unchanged and rotates every curvature phasor by the same angle. The optional gates thus admit six aliases. Direct comparison with the reconstructed phase would resolve this ambiguity in the exact model. The optional check also accepts a genuinely unforced doubler.

Independent Gaussian read errors of variance $\sigma^2$ give variances $14,6,10,46$ times $\sigma^2$ for the unwrapped errors of $R,B,F,J$ respectively. Each first circular moment is attenuated by $\exp(-\mathrm{Var}/2)$. Shared reads couple the statistics, for example $\operatorname{Cov}(B_k,F_k)=-3\sigma^2$. The receiver estimates the angle of mean $\exp(iB)$ early and freezes it. A later change $\Delta\mu$ in slope shifts the ideal projections to $\cos\Delta\mu$ and $\cos(3\Delta\mu)$ within the new affine stretch. Near zero, the joint 0.70 rule allows $|\Delta\mu|\le\arccos(0.70)/3$ before measurement error. Nonaffine drive also leaks into $R$ through its second difference.
