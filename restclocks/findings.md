# Eleven matching pairs where chance predicts 10.9

No star belonged to two pairs. The [pair count](test.csv) falls near the middle of 4,999 velocity permutations (upper rank 0.5264). Reversing the Doppler correction gave six pairs. We found no evidence for a shared clock.

[Gaia DR4](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html) supplied 2,392,500 eclipse models. [Only 169,440](counts.json) also had velocity statistics. Requiring stable, well-sampled velocities reduced the working sample to 4,546. Precision and two usable dips left **3,678 stars**. Of 3,020 photometrically compatible pairs, [eleven](matches.csv) agreed after the velocity correction. A median stellar velocity can be biased by binary motion.

| Artificial network size | Pair-count detections | Network detections |
|---:|---:|---:|
| 4 | 0/100 | 34/100 |
| 8 | 92/100 | 98/100 |
| 12 | 100/100 | 100/100 |

[Injections](sensitivity.md) assumed identical patterns in distinct sky regions, after catalogue selection. Recomputing the null for the first five trials per size gave the same detection counts as the fixed thresholds. No prevalence bound follows.

[Plan](protocol.md) · [Eclipse models](light.json) · [Velocities](motion.json) · [Null](controls.csv) · [Trials](injections.csv)

Use PyArrow 26.0.1 with the repository dependencies. Run `archive.py`, `archive.py --motion`, `check.py`, `screen.py`, then `inject.py`. The two manifests cover 3,576 checksummed files.
