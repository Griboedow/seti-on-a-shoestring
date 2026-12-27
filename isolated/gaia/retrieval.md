# Two archive formats, one selection

27 December 2026. **Retrieval update.** After the first six 24-star DataLink batches we estimated about three minutes per request. The [separate region scan](../sky/plan.md) reads ESA's static Parquet files. We can retain the excluded stars from those files for the [original sample](plan.md), avoiding duplicate requests. Both routes access Gaia DR4 epoch photometry. Agreement between them cannot confirm an event independently.

Use DataLink for the first group in each cell. For the later two groups use the bulk files wherever they cover all selected stars in that batch. Use DataLink elsewhere and log failures. If both products are present prefer DataLink. Check identical sets of source and transit identifiers, detector flags, times and band fluxes in their overlap, with allowance for floating-point serialization. Investigate discrepancies before pooling. Do not copy a duplicate into the region scan or substitute a new star. The original source order, time limit and science thresholds stand.

[ESA epoch photometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) · [File index](https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/_data_file_sizes.txt)

## Archive fallback

11:59 UTC. DataLink returned 11 batches and began returning HTTP 503 on successive requests. We stopped that queue. For **every** unserved batch, including first groups, use the same release's bulk files. Read only the required fields in row groups whose ID interval intersects the frozen sample. Reuse the exclusions from the region scan, compare the two deliveries wherever both exist and keep a manifest. Use DataLink as a fallback for any remaining holes if available. This changes neither the targets nor the rules for events. The bulk archive will not be used to replace an event after examining validation data.
