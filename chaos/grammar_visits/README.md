# Three separated visits to 182 nearby planet hosts

The [fixed sample](selection.csv) contains **182 distinct stars with 394 listed planets** at 1.30–99.56 pc. None of their TIC identifiers appears in the [previous 775-target search](../joint_optical/forecast.csv). For each star the first and last selected sector midpoints are 735–2,422 days apart, with a median of 1,827 days. The [selection plan](plans.md) fixes the three sectors before retrieval and explains why some notable hosts are missing. For example, TRAPPIST-1 has only one listed two-minute sector in this snapshot.

| Selection reason | Hosts |
|---|---:|
| At least two planets after the catalogue flag cut | 139 |
| A transiting planet with listed radius 0.5–1.6 Earth radii | 67 |
| A planet with listed radius up to 2.5 Earth radii and irradiation 0.25–2 times Earth's | 16 |
| Within 20 pc, across all groups | 33 |

These groups overlap. The irradiation group includes eight hosts for which none of the qualifying planets transit. A composite-table radius may be inferred from mass. The cuts select places to look, with no inference about the presence of life or technology. The survey uses unresolved starlight. A positive detection would require independent localization.

| Example system | Distance, pc | Sector A | Sector B | Sector C |
|---|---:|---:|---:|---:|
| Proxima Cen | 1.30 | 11 | 38 | 65 |
| GJ 887 | 3.29 | 2 | 28 | 69 |
| Wolf 1069 | 9.58 | 15 | 41 | 57 |
| Gliese 12 | 12.21 | 42 | 57 | 84 |

## Reproducibility

The [source record](sources.json) gives the NASA Exoplanet Archive TAP query and SHA-256 digests of the decompressed [planet snapshot](planets.csv.gz) and [TESS pointing rows](pointings.csv.gz). The latter subset comes from the [original target-list inputs](../../sync/source_hashes.json). The [extraction code](metadata.py) requires the 96 original list files. The compact snapshots suffice for offline selection. The [initial lock](lock.json) also pins the schedule, archive reader and [filename templates](patterns.csv). These are local reproducibility records with no external timestamp.

Use the [project environment](../../requirements.txt) in this directory. Run `python select_hosts.py` to reproduce the sample. The [downloader](fetch.py) uses the [SPOC two-minute products](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html) on the MAST public S3 mirror. The local archive reader checks instrument and target identities, timestamp convention, nominal integration and cadence order. The digests in each stage manifest refer to source FITS bytes. Run `python fetch.py A B` to replay the first two stages into the ignored scratch folder. Existing successful rows must retain their original file hashes.

All **546 planned products** were available, totalling 1,056,294,720 source bytes. We acquired [A](A.csv) and [B](B.csv) first. The [confirmation lock](confirmation.json) pins both manifests and the [A/B forecast checkpoint](../grammar_optical/confirm_lock.json) before the [C retrieval](C.csv). Run `python fetch.py C` to replay this last stage. A retrieved file may still fail the scientific coverage checks.

Run `python verify.py` for offline verification of the metadata, locks, visit choices and source identities. Add `--cache` to check the downloaded reductions, including dimensions and cadence ordering. The optional `--first-two` flag limits either check to A and B.
