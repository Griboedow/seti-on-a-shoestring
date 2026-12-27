# What survives the quality cuts?

**Real eclipses turn up among rejected signals.** Four archival tests found ordinary astronomical explanations and measurable losses from filtering. None yielded an unexplained technosignature. The strongest localization came from a signal listed twice by TESS. Gaia predicts two eclipses at a neighboring star and ZTF sees both at that position.

[Project](../README.md) · [Results by question](../RESULTS.md) · [Earlier Kepler test](../blind/clocks/findings.md) · [Prior work](../SKIPPED.md)

## Two searches through rejected detections

| Starting point | Independent test | What survived |
|---|---|---|
| [25,170 K2 detections labeled junk](k2/findings.md) | Predict the K2 epoch with Gaia eclipse models. Test later minima with Palomar observations. | 29 matches to 28 Gaia systems. Of 25 chosen for ZTF, the 15 with sufficient coverage all dimmed on schedule. One binary has a period just 1.86 minutes longer than the K2 pointing cycle. |
| [98 TESS false alarms](tess/findings.md) | Project nearby Gaia eclipses to TESS epochs, compare with 1,355 false positives, then check both positions from the ground. | The one matching false alarm duplicates TOI-3985.01. In 542 red-band exposure pairs, the eclipses appear 12.1″ away at TIC 452972463. The separate search for shallow dips at the named stars had inadequate sensitivity. |

The K2 labels come from a published training set. The TESS false-alarm list includes duplicates, variable stars and other cases. Only 23 entries also had the TESS instrument-noise label. No fraction in these samples measures how many genuine planets a mission missed.

## Two tests of measurements an analyst might discard

| Starting point | Signal recovered | Why keep a control? |
|---|---|---|
| [35,078 Gaia visits to 459 OGLE binaries](epochs/findings.md) | Among 437 stars with a measured deep dip at primary eclipse, removing our outlier-flagged visits erased all such dips at 116 stars. | In a separately reserved sample, both colors supported a rejected dip on the old OGLE clock at 161 of 193 eligible stars. Random timing gave 17.7 on average. |
| [ZTF image-quality flags at TESS eclipse times](flags/findings.md) | For 72 systems with coverage, 61.4% of flagged measurements in the primary window lost at least 10% of the light, versus 7.7% in the controls. | Away from both eclipses, flagged measurements dipped about eight times as often as clean ones. Clouds or calibration shifts can mimic a loss. |

Gaia's bit 7 concerns the construction of source averages. The individual measurements remain available. The ZTF test examines exposures marked for poor image quality. These are different decisions in different surveys. In both tests we knew the expected eclipse time from another telescope. An arbitrary isolated dip has much less support.

## How to use this result

Keep questionable points in a separate sample with their flags intact. Predict a time or sky position from a separate instrument before checking those points. Repeat the test at shifted times and on nearby stars. Report both the recovery of known events and the number of unrelated excursions. Check the original catalogs before escalating an apparent anomaly.

The four plans were committed before their validation observations. The [TESS localization](tess/localization.md) and [Gaia color test](epochs/color_plan.md) follow separate predictions recorded after the initial results. The reports identify prior work, archive inputs and sensitivity limits. Everything here uses public data.

## Reproduce the checks

From the repository root with the [project dependencies](../requirements.txt), run the offline verifiers. Full archive rebuilds are described in each report.

```sh
export OPENBLAS_NUM_THREADS=1
for study in k2 tess epochs flags
do
    python "secondlook/$study/verify.py" || exit 1
done
python secondlook/tess/check_ground.py
```
