# Changing infrared light

[10,772 stars](early_files.csv) supplied 167,110 scan pairs. **None of 12 [fixed predictions](predictions.csv) passed at 22 µm.** The largest improvement against both alternatives was 1.39 in χ², below 16.

[One ordering](rows.md) looked good. Its exact permutation probability rose from [0.0025 to 0.030](order.csv) when we kept the two detector strips separate. The strips differed by 5.13 mJy against 0.37 predicted. [101 of 137 neighbours](field.csv) changed in the same direction, median 1.96 mJy. Time and detector position are confounded.

At 6% W2 semiamplitude we recovered [303 of 512](power.csv) simulated 600 K sources but only one at 1,000 K. The hotter spectrum predicts little W4 flux.

[Protocol](protocol.md) · [Methods](methods.md) · Run `targets.py`, `spectra.py`, `retrieve.py`, `reduce.py`, `rank.py`. Repeat retrieval and reduction with `--late`, then run `test.py`, `recovery.py` and `rows.py`.
