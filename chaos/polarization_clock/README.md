# Can the polarization of a bright radio burst carry a clock?

An ideal switch can send one unpredictable, polarized wave into either of two orthogonal states while preserving instantaneous source power. The amplitude ratio and relative phase of the two electric-field components describe the state. The receiver needs no external reference for the carrier phase. We looked for the same switches in two separated radio bands, with a recurring symbol duration across bursts of FRB 121102.

**No switching sequence transferred.** We fit the duration on burst 11A and tested four additional Green Bank bursts. Three of the four supplied enough total power in both bands. Neither the anchor nor any fresh burst passed. The fit favored the longest duration, 43.69 µs, even for nearly constant polarization. Every adequately powered burst then had fewer than eight effective symbols. The primary search had poor sensitivity at that duration.

![Calibrated linear polarization closely tracks total power in 11Q. Four strong pulses retain high integrated linear fractions. Simulated short clocks transfer much better than long clocks.](clock.png)

Two follow-up checks clarify the negative result.

- At 16.38 and 21.85 µs there was enough effective exposure in the four stronger bursts. The signs fitted in band A still gave no positive evidence for opposite states in B. In simulations on their measured envelopes, joint recovery was 20/20 and 19/20 respectively for each of three carrier models, including a chaotic one.
- A separate calibrated reduction of the **same observations** gave 88–99.5% integrated linear polarization in those four windows. An ideal common pair of orthogonal states, each carrying at least 20% of fluence, would give at most 60%. This check is independent of clock fitting. It leaves weak or rare switching open.

Ordinary polarization changes and a switching receiver can pass the test. An instrumental rotation reproduced the source-switch simulation to numerical precision. The data establish neither a message nor a special advantage for chaos.

[Methods, controls and reproducibility](methods.md) · [Data plan](acquisition.md) · [Decision rule](protocol.md) · [Scores](scores.csv) · [Simulation results](sensitivity.csv)

Run `python verify.py` offline with NumPy and SciPy.
