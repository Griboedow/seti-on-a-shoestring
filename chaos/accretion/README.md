# Does an X-ray clock organize the allowed brightness paths?

**Only Vela X-1 retained its clock and relative phase in both later epochs. No source passed the trajectory test.** Its 8.9653-day grid period agrees with the [known eclipsing orbit](https://arxiv.org/pdf/astro-ph/0512529#page=59). In independent simulations on recorded backgrounds, even a perfectly repeated sinusoid could satisfy the clock test without producing the requested three-band relationship.

We tested **18 accreting X-ray binaries** using [definitive NASA RXTE/ASM colour products](https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/ASMProducts/README). These are fitted count rates with time tags. The observable phase is the position within a multi-day intensity modulation. Electric-field phase, photon coherence and rapid heartbeat oscillations are inaccessible to this daily test.

## What transferred

The [fixed plan](plan.md) specified three nonoverlapping 1,800-day epochs, MJD 50100 through 55499. We retained **82,534 source-days** across the panel. Every source had enough data in each epoch. From [epoch A](discovery.csv) we selected the strongest common 3–120 day Fourier frequency of the soft and hard bands. For [epochs B and C](validation.csv) we kept the frequency and epoch reference fixed. We required sufficient power relative to the sampling window, a soft phase change of at most 0.125 cycles, and a hard-minus-soft phase change of at most 0.08 cycles.

| Test | A | B | C | All three |
|---|---:|---:|---:|---:|
| Clock power and phases | 6 | 1 | 2 | 1 |
| Additional phase-dependent path information | 0 | 0 | 0 | 0 |
| Both together | 0 | 0 | 0 | 0 |

![Soft phase and band-difference stability in Vela X-1 and Her X-1, and gains for the path rule across all 18 systems](phase.png)

Vela X-1 gave hard-minus-soft Fourier phases of −0.084, −0.108 and −0.107 cycles. These refer to the complex coefficient with negative exponential in the transform. They describe the shape and timing of the folded signal. They cannot establish a propagation time. Her X-1 retained a strong 34.93-day modulation, close to its [known superorbital cycle](https://arxiv.org/abs/astro-ph/0512529). Its soft phase shifted by 0.136 cycles in B, just outside the limit. The earlier analysis by Wen and colleagues used some of the same observations.

## How to distinguish a clock from a rule

We removed a trend and the first three harmonics of the clock from the **middle band**. We then asked whether a table indexed by the last two daily brightness ranks and a binary clock phase predicts the next rank. Either two or three intensity levels were allowed. The score is the gain in mean log probability over the best of four simpler tables, in bits per consecutive triple. We selected level count and phase offset within A, saved the [fitted tables](tables.json) and applied them unchanged to both later epochs. Ranks and harmonic subtraction use each epoch as a batch. All three bands share instrument and source conditions.

* **Cen X-3** came closest to the 0.025-bit cutoff in A, at 0.02446. Its gains fell to −0.0561 and −0.0150 in B and C. Its published 2.09-day orbit lies below the search band.
* **GRS 1915+105** retained information about the previous two states. A two-state-history predictor improved on the one-state-history predictor by 0.054, 0.029 and 0.026 bits per triple. Adding clock phase failed to help. The selected period of 119.59 days lay at the long-period search boundary and failed the sampling-window check. This says little about its [much faster accretion dynamics](https://arxiv.org/abs/1506.02526).

## Could the receiver detect a hidden rule?

We injected a synthetic clock into the soft and hard bands. In the middle band the next level depended on the sum of the preceding two plus a clock-phase bit, taken modulo the alphabet size. On 10% of updates an independent draw replaced that rule. A new arbitrary message is not decoded in this experiment. Each condition used four seeds on each of the 18 measured backgrounds. Strength is the peak amplitude relative to each band's robust scatter within its epoch.

| Addition | Clock in all epochs | Both tests | Also correct period and alphabet |
|---|---:|---:|---:|
| Phase-dependent rule, 1× | 61/72 | 16/72 | 7/72 |
| Same rule, 3× | 71/72 | 65/72 | 62/72 |
| Same rule, 6× | 72/72 | 71/72 | 70/72 |
| Ordinary sinusoid, 6× | 72/72 | 0/72 | — |
| Independent levels, 6× | 72/72 | 0/72 | — |
| Two-step rule independent of phase, 6× | 72/72 | 0/72 | — |
| Rule inverted after A, 6× | 72/72 | 0/72 | — |

The [504 trials](trials.csv) reuse noise, gaps and some random draws. They measure conditional sensitivity to this construction. They do not model photon counting or all source-dependent systematics. A high score could arise from an ordinary nonlinear process that responds to orbital phase. These results set no prevalence or detection-distance bound.

## Reproduce

Use the [project environment](../../requirements.txt) from this directory. Run `python verify.py` for offline tests of the saved decisions, [sensitivity totals](recovery.csv), phase wrapping, gap handling and a synthetic positive example. The [manifest](manifest.csv) identifies 18 source files totalling 609,756,480 bytes. Each source row in the archive represents one band measurement, so the 3,907,245 rows include repeated dwell times. The analysis uses the [same NASA files](https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/ASMProducts/definitive_1dwell/colors/) through the main site or its public S3 mirror. The optional mirror pass can accelerate a cold replay.

```sh
python mirror.py
python archive_rxte.py
python survey.py discover
python survey.py validate
python inject.py
python figure.py
python verify.py --cache
```

The [local lock](lock.json) records the acquisition and analysis code, source identities, A decisions and tables before validation. Complete source files were already downloaded. The checkpoint has no external timestamp. The last command also checks the cached FITS digests and repeats all 54 epoch scores. For bitwise replay use one BLAS thread. Tiny numerical differences may affect text hashes on other platforms.
