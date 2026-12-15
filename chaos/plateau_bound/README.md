# What the end of the record changes

**A finite observation window reduces the sufficient wait from 48 to 44
packets** for the [same passive receiver](../plateau_link/README.md) against
a negative doubler using one fixed kick slot. Allow the doubler to choose
a different slot in each packet and the certificate starts at **45**.
These are comparisons of bounds on mean accuracy. A different receiver
or tighter proof could give an earlier separation.

| Packets | Passive guarantee | Doubler ceiling, one common slot | Doubler ceiling, timing per packet |
|---:|---:|---:|---:|
| 43 | 0.9887171762 | 0.9888062421 | 0.9888243932 |
| 44 | **0.9888162572** | 0.9888140334 | 0.9888318488 |
| 45 | **0.9889107258** | 0.9888214853 | 0.9888389762 |

The ceiling is largest for slot 1 among the four common slots. Our
[prediction](protocol.md) for variable timing missed an endpoint effect.
At lengths 10 through 48 the largest per-packet ceiling comes from shifting
the **last** command to slot 0. No other position changes. A looser ceiling
does not establish an achievable gain for the doubler.

The tighter comparison uses exactly 3N reads and independent continuous
uniform priors for initial phase, clock offset and drift. It depends on
the record ending. The **48** result still applies if the doubler can see
the entire future. Neither result measures hardware power or channel
capacity. This is a post hoc mathematical refinement with no sky data.

See the [pairing argument and limits](proof.md) and [integer enclosures](bounds.json).
Run `python -B verify.py` here with Python 3.10+ and NumPy for an offline
check. `python -B bounds.py` reproduces the certificates with the standard
library alone. Local hashes pin the inputs and calculation.
