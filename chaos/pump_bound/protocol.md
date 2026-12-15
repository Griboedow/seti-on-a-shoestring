# A supply bound from three stored states

## What is new

[Kuznetsov, Kuznetsov and Sataev, Eqs. 1–5](https://journals.ioffe.ru/jtf/2010/12/p1-9.pdf#page=2) give the switched dynamics. [Ford, Minor and Binnie, §2](https://discovery.ucl.ac.uk/id/eprint/1379243/1/Ford_IOPpaper.pdf#page=3) analyze signed cyclic work for a regular oscillator with stiffness changes. [Lee et al., Figs. 4–7](https://doi.org/10.1103/PhysRevA.67.013808) measured a related optical divider with simultaneous mixing and phase locking. Their hardware does not calibrate this switched model. The [command](../pump_kick/protocol.md) and [parameter sweep](../pump_window/protocol.md) already reported sign scores, availability and amplitude effects. I found no comparison bounding the source work from their three sampled states alone.

This is a new prediction about previously simulated, published-in-repo starts. The selected design and previous phase scores are known. Freeze the comparison before calculating endpoint energies. Do not select any design, adjust thresholds or integrate the dynamics again.

## Prediction and checks

Use the 8,192 paired starts for each design in [packets.npz](../pump_window/packets.npz), retaining every start including failed reads. Use pump-off slots 0, 1 and 3. Exclude preparation and the next bridge from 3 to 4. For each sign separately, predict that the selected design's sum of lower bounds on positive source work exceeds **100 times** the sum of regular upper bounds, and that this inequality holds individually on at least 95% of starts. Require both tests also under the radius sensitivity below. The factor 100 specifies a two-order-of-magnitude gap. Report the original design and uncommanded branches as diagnostics. Trials share initial states. There is no independent population significance test.

Use the same unit masses and divide every energy by ω²/2, where ω = 2π in simulation units. At the observed boundaries write

    z = (x, ẋ/ω, y, ẏ/(2ω))
    X = ||z[:2]||²,   Y = 4||z[2:]||²,   E = X + Y.

Let M be the exact homogeneous decay matrix acting on the last pair in stage II. It is the exponential of [[0,2ω],[−2ω,−1.6A/S]] times 4S, with (S,A) = (8,2) selected and (1,1) original. Stage II dissipates D₂(z) = Y − 4||M z[2:]||² independently of the sign. All omitted dissipation is nonnegative. For each signed and zero-command branch use

    B = E₃ − E₀ + D₂(z₀) + D₂(z₁)
    L = max(0, B).

B bounds net external work from below. L bounds total positive external work from below, even if negative work is returned perfectly. Keep the final minus initial store. The unobserved slot 2 contributes no assumed loss. With m = ||M||₂² and independent ±1% errors on each normalized mode radius, even allowing arbitrary directions, use

    L_low = max(0, 0.99² [E₃ + (1−m)Y₁] − 1.01² [X₀ + mY₀]).

This is a stress test of endpoint values, not an error estimate for the solver. It uses D₂(z₀)−Y₀ ≥ −mY₀ and D₂(z₁) ≥ (1−m)Y₁.

## Regular reference and command

Give an unloaded, lossless regular oscillator the entire starting energy E₀ in one mode. Apply the same two stiffness switches once, for 4S, after slot 0 as in the regular benchmark. Let d = ±0.995π/32 and r = 1 + d/(4Sω). Ignore recovery of negative work. The positive jump costs at most

    U = E₀ (r²−1)       for r > 1
    U = E₀ (r⁻²−1)      for r < 1.

The first jump is positive for higher frequency and bounded by the energy at maximum displacement. For lower frequency the return jump is positive. Its displacement is x_out = x_in cos d + (ẋ_in/ω) sin d / r and x_out² ≤ E₀/r² for the regular reference. Use 1.01² U for sensitivity. Report the tighter reference with X₀ alone as a diagnostic. At zero command the unloaded reference has zero work and no ratio is defined.

Separately report the **actual stiffness contribution** at slot 1 of the pumped device. It is (r²−1)(x_in²−x_out²) net. Its positive part counted jump by jump is (r²−1)x_in² for up-detuning and (1−r²)x_out² for down-detuning. This excludes changes to subsequent pump and coupling work. Subtracting lower bounds with and without a command cannot identify incremental cost.

Verify hashes, shapes, all means and counts offline. Check the analytic stage matrix against a matrix exponential, and the switch bound against the exact operator norm for all initial phases. Record whether each prediction passed. The two designs need not give the same sign accuracy. These are bounds on ideal model work during the interval, without input energy for preparing the store, external clock or driver overhead, or energy for observing or transmitting a waveform. They cannot establish a wall power ratio or a cost per reliable bit.
