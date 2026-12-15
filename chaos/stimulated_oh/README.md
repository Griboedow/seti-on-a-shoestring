# Can the OH cloud in front of B1641−45 relay small changes?

**A 5% amplifier adds only 0.05% of the original power when the illuminating pulse changes by 1%.** The much larger change in the transmitted signal would mostly be the seed itself. In 2.17 hours of new-to-this-study Parkes data, neither test pool met our threshold for recovering the additional line power. We found no readable alternation of that component.

This is B1641−45, also called J1644−4559. [Weisberg et al.](https://arxiv.org/abs/astro-ph/0505231) established that pulsar radiation stimulates 1720 MHz emission in foreground OH. We measured the published spectral response, then tested it in 14 later recordings from seven dates. We have folded **power versus pulsar rotation phase**, with no recorded electric-field phase or individual pulse sequence.

![Published spectra, seven date-specific estimates of extra pulsed power and calibrated alternation sensitivity](response.png)

## How much power was added?

The [authors’ plot markers](published.json) give a local 1720 MHz peak of **1.052 times** the continuum. A [Gaussian fit](published_response.csv) gives 1.047 at −44.96 km/s, with an observed width of 2.52 km/s. The separate 1612 MHz observation shows absorption at about the same velocity. These numbers come from the original plotting commands, with a second rendering checked for consistency. They are a reconstruction of the same published data.

We then measured a fixed 2 km/s template at −45 km/s on the [later dates](methods.md). For each observation, a four-bin gate was located using frequencies outside the line. The pulsed signal is the difference between this gate and its phase baseline. The excess is the fitted component above the local pulsed continuum, as a fraction of that continuum.

| Sample | Extra pulsed power | Half a cycle away | Decision threshold | Outcome |
|---|---:|---:|---:|---|
| A, reception check | +5.37% | +1.30% | 6.78% | Pilot |
| [B + C](gains.csv), first check | +4.75% | −3.00% | 9.11% | Below threshold |
| [D–G](new_gains.csv), replication | +3.69% | +0.35% | 3.83% | Below threshold |

All seven date means were positive. In C, one file had unusually large variations away from the pulse. We retained that result and [specified a quality cut](replication.md) before acquiring the next four dates. All eight new files passed it. The thresholds use both within-file variability and ten displaced spectral controls. Neither check independently establishes a new detection. The estimates are compatible with weak natural amplification.

## What modulation could we read?

* **Power.** We tested a [two-state signal alternating between consecutive folded rows](toggle.md). In D–G the measured line alternation was −0.60% of the seed, against a 4.57% cut. Only one date had the expected sign. [Injected](new_modulation.csv) seed variations of ±1% and ±10% failed. A perfectly aligned ±100% injection just passed in D–G and failed in [B+C](modulation.csv). This is one realization per strength, so it gives no recovery probability.
* **Timing.** The 128 bins are 3.56 ms apart in the folded profile. For D–G a small-shift fit to the excess relative to the seed gave +0.29 ms with 0.58 ms scatter at displaced frequencies, assuming 5% gain. This is compatible with zero. The apparent shift in the noisier B+C pool was larger than a bin and outside the linear approximation. Neither estimate measures a propagation delay.
* **Cadence.** Each [integration](timing.csv) contains 9.978 s of folded data. Adjacent row offsets differ by about 22 or 23 rotations. The alternating test is tied to row order. It cannot resolve modulation within a row, a stable 44-rotation clock or rapid changes in the original electric field.

The same broadband seed and the stimulated radiation enter one beam. There is no separate copy of the input wave. The natural line response provides no evidence of control, deterministic chaos or communication. See [methods, sources and reproduction](methods.md) for what was measured and how to repeat the offline checks.
