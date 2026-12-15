# Sampling check before hard-rate tests

The [initial coverage](coverage.csv), based only on ASM B, gives eight
pairs in 2007 and **two** in 2010. The primary requirement of at least
five pairs per test event already fails. No hard-band scoring or fitting
has taken place. The three hard-only controls have no qualifying pairs.
Pooling adjacent days can skip fast crossings. Test how much information
the same readers retain when matching individual days.

Use individual MJD days with at least three valid ASM dwells per band
instead of six spanning at least two days. All rate, error, exposure,
chi-square and S/N rules, the 10% caliper, the 9-day exclusion and the
10–75% brightness range stay fixed. Keep the original three-day peak
times and peak levels. Use preceding 6, 12 and 24 days with at least
half observed, and the same direction diagnostic over 12 days on each
side. Availability may differ between instruments. Repeat the original
thresholds and regressions by recalibrating on the **same training
events** only. Report exactly the same metrics and cuts. No further
search over bin size or quality cuts. These measurements overlap the
original data, so they cannot reverse the primary coverage failure or
serve as another independent experiment.
