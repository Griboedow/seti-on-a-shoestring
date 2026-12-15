# One more measurement separates two lookalikes

**The skewness check kept every previously recovered tent signal in these trials.** It rejected 119 of 127 accepted stochastic matches at unit strength and all 161 at double strength. It also kept every accepted example of a second stochastic process with Gaussian inputs. This resolves one ambiguity while leaving another.

The [previous comparison](../moment_match/README.md) constructed a one-step stochastic process with the same four ideal measurements as a mixed tent reference. Their skewness differs. We used the midpoint of the two predicted values, −0.919 and −2.327, to set the extra cutoff at −1.623 before the new injections. In each later target visit we multiply the two trimmed copies by their average, then divide the mean product by the estimated common power raised to 3/2. Both visits must exceed the cutoff. The original comparison-direction veto is unchanged.

## Fresh simulations on six Green Bank backgrounds

Every row contains 192 placements. Both columns of decisions include the blind tile and lag search and the old four-measurement gate. The median uses the 384 later target scans per row, including those from failed placements.

| Input rms | Reference | Median skewness estimate | Before | With skewness |
|---|---|---:|---:|---:|
| 1 | Tent | −0.770 | 128 | 128 |
| 1 | Matched stochastic | −2.047 | 127 | 8 |
| 1 | Gaussian memory | −0.784 | 54 | 54 |
| 2 | Tent | −0.868 | 160 | 160 |
| 2 | Matched stochastic | −2.222 | 161 | 0 |
| 2 | Gaussian memory | −0.907 | 97 | 97 |

The [Gaussian memory process](../moments/README.md) was outside the two-law design of the cutoff. Its survival shows why passing these tests cannot establish deterministic chaos. All examples used synthetic repeating halves on previously studied data. These counts give no sky detection rate.

[Protocol](protocol.md) · [Results](counts.csv) · [Individual decisions](trials.csv) · [Source hashes](lock.json)

Run `python verify.py` for direct integration of the mixed tent law, enumeration of all 27 stochastic triples and checks on all 1,152 decisions. Run `python experiment_skew.py run` with the [extension reductions](../extension/README.md) to reproduce the experiment, followed by verification.
