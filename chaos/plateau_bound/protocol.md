# Finite observations after a single weak command

This is a post hoc refinement of [the train comparison](../plateau_link/proof.md).
An exploratory calculation already gave a possible crossing at 44 packets for
slot 1, or 45 if only the clock is shifted. The original, future-independent
bound crosses at 48. Those numbers are inputs to this audit. No sky records
or new simulations are used.

The [single-packet invariant](../kick_reference/theory.md) removes nuisance
directions. The train study pairs two indistinguishable future trajectories.
[Lalley and Nobel](https://arxiv.org/abs/nlin/0604052) discuss difficult
trajectory pairs under noise. [Scharf and Friedlander](https://doi.org/10.1109/78.301849)
treat projection away from structured interference. We found no previous
calculation here of the finite-record nuisance translation with a deleted
sample and a different predetermined timing in each packet.

## Scope and prediction

Keep the [original experiment](../plateau_link/protocol.md), including the
passive decoder, all endpoints, equal fair independent signs, displacement
δ = π/32, noise σ = δ/2 and observed ticks 4k + {0, 1, 3} for 0 ≤ k < N.
Observe only these 3N angles. Independent initial phase, offset and slope
are continuous and uniform on the circle. No uncharged past or future,
side channel, known seed, pilot or reset. Keep the drive common to a pair.

For the negative doubler extend the fixed slot 1 to any preassigned slot
0, 1, 2 or 3 within each packet. Include a command on the erased tick and
a command after the last read. A sign can select between two specified
times for its own packet. No label may affect any other packet's inputs.

Before enumerating all the timings we predict the best timing in the
upper bound is still slot 1 at the crossing. Test this by taking the
maximum over slots separately at each position. Report the first strict
separation through N = 48 for the fixed slot, the clock-only projection
and the extended timing class. Report any exceptions to slot 1. Treat
rank loss at N = 1 explicitly. Use rational interval arithmetic for the
crossings, a separate matrix projection and forward trajectories as
checks. Longer trains already have the original certificate. The results
bound the mean over scheduled signs. No claim of an optimal receiver,
necessary waiting time or measured hardware advantage follows.
