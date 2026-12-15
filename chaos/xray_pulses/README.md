# Four-spin words in accreting X-ray pulsars

Could an attenuator reuse a spinning neutron star's beam and clock despite irregular accretion? We tested a specific code. In each four-spin word either the first and fourth or the middle two pulses are dimmed only around the peak. The receiver searches for a stable frame with changing symbols. [Rationale and prior work](design.md) · [Frozen test](protocol.md) · [NICER sample](selection.csv)

**No candidate in five held-out visits.** After training on two visits, the receiver retained 6,101 spins and 6,560,612 photons. No visit met the 0.50 contrast-power threshold. All five scored below their opposite-window controls. Both targets failed the [multi-visit test](omnibus.csv).

| Target | Usable spins | Four-spin words | Test score Q | Family rank under phase randomization |
|---|---:|---:|---:|---:|
| Her X-1 | 3,189 | 773 | 0.347–0.395 | 0.8000 |
| Cen X-3 | 2,912 | 688 | 0.364–0.405 | 0.4825 |

**The useful resource was the predictable phase.** With a known frame and equal expected photon loss, concentrating the simulated attenuation at the peak improved decoding over dimming whole spins. At 20% peak depth, peak-only bit error was 8.6% for Her and 4.0% for Cen, against 23.0% and 14.0% for broad attenuation. Dividing by the rest of the pulse slightly hurt on the actual data. Natural shape fluctuations limit the benefit of that reference.

Blind detection was much harder. At 10% peak depth just 1 of 160 simulated visits passed. At 20% it was 136 of 160 with fixed clocks. A separate event-level experiment refitting the clock and peak passed 31 of 40 at 20%. These are repeated injections into five backgrounds. They do not establish weak-signal exclusion, deterministic chaos, transmitter feasibility or a general energy advantage.

Run `python verify.py` offline. See [measurements and replay](details.md) for phase checks, controls, assumptions and raw event verification.

