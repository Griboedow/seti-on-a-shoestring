# Fresh maser voltages and a search for another field

**Three OH lines in the 6 February 2016 W3 recording have enough contrast for a later phase test.** This is a separate observation of [W3(OH)](../masers/README.md), about 685 days before the 2017 data. The [archive and catalogue audit](coverage.md) found no additional maser field with comparable coverage. We also checked the nearest available 6.7 GHz methanol pointing. It was too far off axis for its weak result to constrain the maser.

![Power contrast and short-lag field correlation in the confirmation samples](summary.png)

| Line in MHz | Initial contrast | Fixed-bin check | Other direction in check | Check at 87 µs, X / Y | Qualified |
|---|---:|---:|---:|---:|---|
| OH 1612 | 1.42 | 1.41 | 0.99 | 0.061 / 0.074 | No |
| OH 1665 | 6.90 | 6.92 | 0.90 | 0.291 / 0.225 | Yes |
| OH 1667 | 3.72 | 3.65 | 0.96 | 0.307 / 0.406 | Yes |
| OH 1720 | 1.58 | 1.60 | 0.99 | 0.083 / 0.099 | Yes |
| CH₃OH 6668 | 1.07 | 1.02 | 0.95 | 0.010 / 0.017 | No |

## What survives in the voltages?

The [plan](plan.md) fixed the targets, receiver choices and cuts before acquisition. [Selection hashes](selection_lock.json) cover the inputs. The [first interval](acquisition.csv) selected the strongest local feature in each window and one common frequency convention for OH. The [frozen settings](forecast.json) and [hashes](lock.json) preceded the [check interval](results.csv). Each OH excerpt spans 0.705 s, each methanol excerpt 0.716 s. The intervals are contiguous within each scan. They can share both the astronomical signal and interference.

Contrast is power in a 1.97 kHz window divided by the mean power in two adjacent windows. The cut requires ≥1.5 and ≥1.3 times the comparison contrast in both intervals. Power is in digitizer units. HIP 9480 was 9.36° away and observed 355 s later, so it only tests persistence at the same instrumental frequency. The 1665 MHz feature lies 29.5 kHz from the coarse-channel edge, with both controls toward the interior. Its contrast is sensitive to the band response. The two main lines share a channel. Neither the lines nor the controls are independent trials.

The last numeric column gives the magnitude of the normalized complex electric-field correlation after mixing and averaging every 256 samples. At 1665 MHz both receptors first fall below half their lag-one magnitude at 262 µs. At 1667 MHz this occurs at 175 and 262 µs. The largest lag-one control among those two lines was 0.034. Neither 1720 MHz receptor crossed the 0.1 threshold to report this scale. [All 32 lags](coherence.csv) use within-block pairs. A narrow spectrum alone produces short-lag correlation. Quantization, time averaging and overlapping spectral components affect the scale. It gives no intrinsic lifetime, long-term phase connection or evidence of a message.

## What was reserved?

The scout used only blocks 2–5 and 6–9 in file 0000. [Initial reservations](reserve.csv) give inclusive offsets for blocks 10–127, another 20.81 s per OH channel, plus all later files by design. The [separate moving-path study](../drifting_echo/protocol.md) subsequently selected blocks 16–31, 48–63 and 96–111 of the 2016 W3 and HIP 9480 records. Those ranges should no longer be counted as untouched for a new search.

## Reproduce

Use the [project environment](../../requirements.txt). Run `python verify.py` for offline checks on the bundled tables, selections, block boundaries and digests. The [six source records](files.csv) give the archive URLs and catalogue MD5 values. We checked 91,725,824 bytes across [88 initial](early_ranges.csv) and [88 confirmation](check_ranges.csv) ranges, with SHA-256 per range. Full-file MD5 values were not verified. All 48 sampled headers passed packet and dropout checks.

In a working copy, the following commands fetch only the required blocks when missing, repeat the measurements, retrieve catalogue metadata and verify the cached inputs offline. The catalogue step can change as new records are published. Use `python verify.py --raw` for a replay independent of the current catalogue.

```sh
python source.py
python scout.py train
python scout.py check
python inventory.py --fetch
python verify.py --raw --catalog
python plot.py
```
