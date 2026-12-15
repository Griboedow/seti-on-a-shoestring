# Can the Nançay receiver work on CHIME voltages?

The [Nançay test](../bright_grid/README.md) recovered a simulated four-sector pattern on three bursts from one source with 16 µs cells. Those 24 replays reuse the same angular errors. To learn whether the physical conditions recur, take a **new telescope and new sightlines** at a different sampling interval. A shared polarized signal strong enough in two disjoint frequency sets may provide a phase reference on several successive samples. We need to measure its stability as well as its amplitude.

[CHIME/FRB](https://arxiv.org/abs/2311.00111) report 140 beamformed events. [Pandhi et al.](https://arxiv.org/abs/2401.17378) study polarization and position angle variations. The [archive](https://doi.org/10.11570/23.0029) supplies voltages and example analyses. Neither that work nor this repository reports a two-step sector forecast on those voltages. The catalog, examples, file lists and a 4 KB HDF5 signature from FRB 20190624B were inspected before selection. No signal samples were scored.

Use [Baseband Catalog 1, 2024v1](https://chime-frb.ca/catalogs/basecat1) JSON SHA-256 `499b5f13e6fd1ece31e67c21c12b54c5ef4eab7b5b3c0db2a48c7ca8cd91c9e4`. Take finite numeric fluence >0 and linear fraction >0.50, published time resolution 2.56 µs and duration at least 1 ms. The cuts reflect the catalog inspection. Four events qualify. In descending order of fluence times linear fraction, take:

1. FRB 20190624B, event 42295086, the polarization example. Use for development of the reduction.
2. FRB 20190423A, event 37637444.
3. FRB 20190617A, event 41643446.

Leave FRB 20190411C unopened as a reserve. Treat the second and third sources as independent opportunities with their own unknown orientations, never consecutive samples of the first source. This selection favors a strong short-term polarized signal. It cannot measure prevalence. The actual field phase and twice the polarization angle are different observables. The principal comparison is on polarization to allow direct transfer of the earlier receiver.

Download unaltered HDF5 files to ignored scratch storage. Check full byte counts and service MD5 and record SHA-256. Inspect only metadata before fixing the sky and sensitivity tests. Credit the collaboration and preserve the original file identities. No voltage dumps in the repository.
