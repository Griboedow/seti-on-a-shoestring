# Three later visits to stars with large flares

We selected **138 targets** from the [Günther et al. flare catalogue](https://doi.org/10.26093/cds/vizier.51590060). In sectors 1–2, these targets had a median of nine catalogue outbursts and a median peak flare amplitude of 31.6% above baseline. The catalogue reports a rotation period for 114 of them. These numbers characterize the original selection observations. The new analysis uses only subsequent sectors.

| Selection step | Distinct TIC identifiers |
|---|---:|
| [Published catalogue subset of columns](catalogue.csv.gz) | 1,228 |
| At least five outbursts, peak at least 5%, no duplicate flag | 366 |
| Exclude the earlier 957 targets and the echo sample | 352 |
| Three eligible later sectors with consecutive midpoint gaps of at least 180 days | 138 |

The [fixed selection](selection.csv) records actual target-list sector assignments. Its first and last visits have a median separation of **2,337 days**. The shortest interval between adjacent visits is 271 days. This selects heavily observed fields and stars with unusually noticeable historical events. Instrumental effects can recur in the same pointings. A flare history alone gives no assurance that activity continues, or that photometry isolates a particular star.

## Metadata and replay

The [selection plan](plan.md) describes the previous searches, rationale and choices. In the compact catalogue, Nout and Nfl count outbursts and individual flares respectively. Amp_max and Amp_mean are dimensionless relative amplitudes and Prot is the adopted rotation period in days, when available. [Source digests](sources.json) identify the original VizieR response and the decompressed reduced tables. VizieR request timestamps may change. The [TESS pointing rows](pointings.csv.gz) come from the original [target lists](../../sync/source_hashes.json) restricted to catalogue TICs and sectors 3–96.

With the [project environment](../../requirements.txt), run `python select_flares.py` to check the selection from the compact data without network access. The optional `rebuild` argument is for rebuilding the snapshots in a disposable copy using the original 94 cached target lists. The [initial lock](lock.json) pins inputs and code. Run `python fetch.py A B` to replay the [first](A.csv) and [second](B.csv) acquisitions. The [downloader](fetch.py) uses the [same two-minute archive reader](../../sync/archive.py) and [staged checks](../grammar_visits/fetch.py) as the nearby planet sample, with a separate cache. No stellar flux statistic enters the choice of visits.

The [confirmation record](confirmation.json) pins the first two stage manifests and the [A/B forecast lock](../return_optical/confirm_lock.json) before requesting [stage C](C.csv). These are local reproducibility records. All **414 products** were available, totalling 823,988,160 source FITS bytes. Each SHA-256 refers to the downloaded FITS file. A successful retrieval can still fail scientific coverage checks.

Use `python fetch.py C` to replay the last stage. Run `python verify.py` for offline checks on the sample and manifests. Add `--cache` to audit identities, array dimensions and cadence ordering in the local reductions. An optional `--first-two` restricts either audit to A and B.
