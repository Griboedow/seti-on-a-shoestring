# Two stars, one arrival time

**No pair passed.** We [selected](https://github.com/Griboedow/seti-on-a-shoestring/blob/6061278/arrivals/protocol.md) 5,860 chances to see two stars brighten for the same three minutes after light-travel correction. Of 3,473 usable TESS trials on 413 stars, none reached 3% on both stars. The best score was 1.705 against a required 4. In 9,999 night shifts, 49.64% of maxima were at least as high.

![The strongest pair in TESS and ZTF and the distribution of shifted-night maxima](arrivals.png)

We [froze 12 pairs](https://github.com/Griboedow/seti-on-a-shoestring/blob/70e78f9/arrivals/nominations.csv) before opening [ZTF](ground.csv). For the strongest pair, 452 s between exposures became 12 s after correction. TESS gave +1.28% and +1.72%. ZTF gave −0.64 ± 3.06% ([secondary check](secondary.md)) and −0.42 ± 1.75%.

| Numerical gate | Measured | Add 5% | Add 10% |
|---|---:|---:|---:|
| TESS pairs | 0/3,473 | 2,342/3,473 | 3,059/3,473 |
| ZTF stars with coverage | 0/18 | 0/18 | 13/18 |
| ZTF pairs with coverage | 0/6 | 0/6 | 3/6 |

The injections measure each threshold separately. The trials shared 99 pairs of exposures. Their timing windows covered only **1.83 hours** in total. Rare pulses remain possible.

[Timing, controls and reproduction](checks.md)
