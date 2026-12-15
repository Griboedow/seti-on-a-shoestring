# Longer observations of 80 new pulsars

**No source or population passed the preselected thresholds.** The added rotations made a large difference in controlled trials. The all-pairs receiver recovered **548 of 616** synthetic half-scale responses on full records. On the first 1,024 rotations of those same records, it recovered **111 of 616**.

| Test | Pulsars | Population p | Decision threshold | Best corrected individual p |
|---|---:|---:|---:|---:|
| [Four pulses, original receiver](response/README.md) | 77 | 0.9024 | 0.0125 | 0.2841 |
| [Four pulses, all pairs](response/README.md) | 77 | 0.9356 | 0.00625 | 1.0000 |
| [Polarization triples](polarization/README.md) | 78 | 0.6854 | 0.00625 | 0.03928 |

The 77 response targets are a subset of the 78 polarization targets. The [first sample](../README.md) and both pilots were excluded by name. The [response rules](response/protocol.md), [polarization rules](polarization/protocol.md) and [list of targets](data/sample.csv) were fixed before measuring the new sample.

The [12 archives](data/README.md) contain one qualifying-frequency observation per pulsar. We used all 80 previously untested records with at least 2,048 rotations. Of 500,912 rotations, 495,269 passed shared quality checks, spanning 26.54 hours. The median record increased from 1,042 to 3,419 rotations and from 9.72 to 15.01 minutes. This selects many fast pulsars. The paired injections compare durations on identical targets to separate the effect of longer records from changes in the source list.

![Individual recovery of a planted four-pulse relation and its sensitivity to key errors](response/recovery.png)

The leading polarization result, J1836−1324, missed its threshold. In [110 additional rotations](tail/README.md) from the end of the same observation, the alignment advantage changed sign. The follow-up was chosen after ranking sources and carries no separate discovery claim.

## Offline replay

From the repository root with the [project environment](../../requirements.txt), run `python pulsekeys/deep/verify.py --full`. Omit `--full` to skip the main response injection replay. The code checks the target overlap, archived results and independent calculations. [Raw acquisition](data/README.md) uses verified byte ranges of the [MeerKAT release](https://doi.org/10.5281/zenodo.18980772). Git holds the reduced measurements and reproducible input references. The 3.96 GB of downloaded ranges and decoded profiles are cached locally.
