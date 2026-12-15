# Additional visits to three flare-selected targets

We retrieved every eligible unused two-minute sector for the three stars selected in the [activity follow-up](../return_optical/epochs_plan.md). The [fixed schedule](selection.csv) contains **56 visits** between the earlier A and C epochs. All 56 [SPOC products](manifest.csv) were available, totalling 107,409,600 FITS bytes. None shares an input file with the [original experiment](../return_visits/README.md).

| TIC | Excluded A, B and C sectors | Additional visits |
|---|---|---:|
| 38586438 | 4, 39, 90 | 30 |
| 269762258 | 27, 39, 68 | 4 |
| 308451526 | 4, 38, 90 | 22 |

This is a selected follow-up with unequal coverage. Several additional sectors are adjacent in time. They can sample the same stellar activity and instrumental conditions. They do not represent 56 independent stars. Retrieval is separate from the quality and measurement requirements of the scientific test.

The [plan](plan.md) gives the eligibility rules. The [local lock](lock.json) records the [analysis checkpoint](../return_optical/epochs_lock.json), selection and retrieval code before acquisition. Each SHA-256 in the manifest identifies the source FITS bytes. In the [project environment](../../requirements.txt), run `python select_epochs.py` to check the metadata selection and `python verify.py` to audit the saved manifest offline. Run `python fetch.py fetch` to replay the retrieval into the ignored scratch folder. Then `python verify.py --cache` checks the reduced file identities, dimensions and cadence ordering as well.
