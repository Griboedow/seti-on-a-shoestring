# Do both changes occur in the same scan?

Two artificial failures motivate a stricter check before validation. Separate band medians can pass with W1 dips in half the visits and W2 rises in the other half. Shifting both bands together can also reward a deep W1 eclipse with only noise in W2.

Keep the [original rule](protocol.md) and report a second count.

- For each central scan take the weakest signed difference against the two shoulder medians in both bands. In each time interval require a median ≥2.5% and passing scans in ≥3 visits. Require a gap >3 days across the split.
- Repeat the same late shifts. Compute the weaker standardized contrast separately in each band and require 12 × max(p₁, p₂) ≤0.05. This checks both marginal signals without assuming independent bands.
- Apply both checks to injections. Archive flags and the optical orbit remain fixed.
