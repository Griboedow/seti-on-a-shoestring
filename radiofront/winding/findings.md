# Three single-band turns, none repeated across the band

**No profile passed the four-channel prediction.** In [1,271 MeerKAT pulsars](aligned.csv), 633 had an eligible interval in a training channel. After correcting propagation delay, **490** had sufficient simultaneous coverage in at least two channels per half. The [screen](plan.md) searched 1,323,324 overlapping windows. Three met the single-channel rule. None matched a second training channel, so none advanced to validation. A separate [Lovell magnetar control](Lovell.csv) gave no single-channel match in 98,761 windows from 51 of 61 profiles.

![V as a fraction of polarized flux in two pulsars and full vector errors across frequency](turns.png)

**J0624−0424** gave two overlapping fits starting at bin 985 in the lowest channel, with periods 27 and 28 bins. The plot shows 27. Channel 2 had complete coverage and RMS chord errors of 0.251 and 0.278 against a fixed limit of 0.18. Even the nearest channel, shown in gray as a diagnostic, missed the limit.

**J1645−0317** gave a nine-bin fit spanning the end of the rotation. All channels had usable signal there. The best other training channel gave 0.195, and the best validation channel gave 0.207. Complete [measurements](anchors.csv) include channels lacking usable coverage, whose residuals are descriptive only. The circular component can look similar when the full trajectory differs. Natural changing mode mixtures, pulse evolution, fractional-bin delays and propagation all matter. The screens are geometric and have no probability interpretation for extraterrestrial origin.

## Aligning the folded profiles

The first analysis used [stored bins](TPA.csv). It had only 46 stars with common exposure. All 1,271 archives indicated that dispersion correction was off. We fixed a [header-based correction](alignment.md) after seeing that first search. It left every single-channel count unchanged. Across subbands, the median of each star's median pairwise intensity correlation rose from −0.021 to +0.807. [Registration](shifts.csv) improved 1,246 stars without optimizing on intensity or polarization. The corrected analysis uses the same data. The two runs cannot independently confirm one another.

## Recovery depends strongly on mixing

We repeated all channel and window choices on [64 simulated catalogs](aligned_catalogs.csv), each with one insertion per eligible star in a bright window up to 32 bins per turn. Every case used 31,360 trials. The columns count profiles with at least one fitted training channel, a pair, a four-channel hit, and a hit within one bin of both inserted start and period.

| Polarized signal | One | Pair | Hit | Correct slot |
|---|---:|---:|---:|---:|
| Complete rotation | 29,929 | 24,345 | 14,529 | 14,455 |
| 75% rotating contribution | 12,976 | 2,581 | 260 | 207 |
| 50% rotating contribution | 1,562 | 169 | 13 | 4 |
| Frequency-dependent rotation rate | 26,858 | 0 | 0 | 0 |
| Rotating dipole and mode conversion | 0 | 0 | 0 | 0 |

Neither control produced a hit anywhere in its 64 catalogs. Those two simulations cover a limited range of natural physics. Even complete replacement recovered only **46.1%** of placements. Of 490 stars, [45 never recovered](aligned_stars.csv) and 47 recovered every time. We would readily miss a weaker superposed signal. The interleaved bands use the same source, observation and receiver. Folding loses intermittent or wandering turns.

## Replay

Run the following here with the repository Python environment and a C++17 compiler available as `g++`. The two [archives](inputs.py) are checked against SHA-256 digests and read without unpacking to the working tree. A second run reproduced all nine CSV files byte for byte.

```sh
python inputs.py
python search.py
python recovery.py
python dispersion.py
python recovery.py aligned
python verify.py
python figure.py
```

[Independent NumPy FFT and SVD fits](verify.py) bypass the C++ variance filter, reproduce every candidate on both telescopes and check the same per-profile counts of windows and endpoint closures. Synthetic checks cover rotation wrap, reversal in validation and loss of a channel. The [stored-bin simulations](TPA_catalogs.csv) and [per-star table](TPA_stars.csv) document the initial run.
