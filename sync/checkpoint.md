# Checkpoint after A and before the independent clocks

The [design](protocol.md) and [geometric sample](forecast.csv) were frozen in commit `b03c294`. This checkpoint records all A outcomes and exact B predictions before opening any B light curves. The scripts use the target-sector pair as the archive key. Timestamps are BJD TDB minus 2457000, in days.

[All 694 A light curves](manifest_discovery.csv) were retrieved. Sixty-six failed the crowding criterion and three lacked sufficient good coverage. Among the 625 remaining [whole-sector peak measurements](peaks_discovery.csv), 88 were within two timing errors of the corresponding prediction. Six of these had a pulse score of at least eight. The score is a detector statistic, without a Gaussian false-alarm interpretation.

The [A timing statistic](discovery_test.json) was 60.47, compared with a sector-permutation mean of 62.00 and an upper-tail probability of 0.60588. The A data show no population excess. The brighter subset, negative excursions, camera-stratified control and ±20 microarcsecond parallax shifts also have upper tails greater than 0.10.

[conditional.csv](conditional.csv) reserves all 397 B visits. The 48 with `pos_nominated=True` concern 31 stars. For these, use `pos_prediction` as the arrival and `pred_sigma_d` as the conditional timing error. Their median uncertainty fell from 59.99 hours to 1.39 hours under the hypothesis that the A peak traced a prompt response. Six B predictions follow A peaks scoring at least eight, on four distinct systems. Keep all other available B visits in the within-sector permutation pool. Low A scores do not exclude an entry from the population test. The negative-control columns are kept separately.

This is an out-of-sample validation within an archival survey. The follow-up can precede A in calendar time. Its light curve is withheld until this checkpoint is published.
