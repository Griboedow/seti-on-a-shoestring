# Four comparison events at TESS

27 December 2026, 12:20 UTC. [The specified Gaia analysis](plan.md) is complete for all 2,448 stars. None of the 12 primary events occurred in the relevant TESS sectors. Freeze every on-chip comparison in [ranked.csv](ranked.csv), SHA-256 `4a78ff86632c162716e0ade2d0e8667b65499496bc5339615c18870a25b08d9f`, before opening any validation pixels or individual CCD measurements for these locations. Use exactly the [same TESS test and shifted dates](../sky/frames.md) and [instrument controls](../sky/detectors.md) as in the separate survey. No control can become a positive finding in the primary experiment.

The [prior-work search](plan.md) applies. We checked the Gaia flags at all four positions, this repository and the public [Skydex file list](https://github.com/macrogrants/skydex/tree/7348e4bc2c620949f99f571c6ccecbaf8e8b8701) for the numerical Gaia IDs. Three have NON_VARIABLE and the last POSSIBLE, with no class. These labels cannot exclude binaries. Catalog cross-identification and a check for previous eclipses would be required before interpreting any counterpart. The [CDS service notice](https://cds.unistra.fr/) and errors from mirrors currently limit that check. Use all quiet Gaia comparisons available in the local row and the fixed off-source TESS apertures. Examine neighboring catalogs within 35 arcseconds where available. Positions are Gaia DR4 degrees at reference epoch.

| Source | RA | Dec | Sector | Why it is a comparison |
|---|---:|---:|---:|---|
| 1651083289413519488 | 259.915063 | +71.662785 | 19 | G-only selection, weak RP and additional AF flags |
| 4765504018662063488 | 88.426454 | −57.676430 | 7 | Small G loss, no RP |
| 4762395153830080640 | 73.698451 | −58.541722 | 6 | Not a unique G dip, weak colors |
| 1637354409272082432 | 259.098589 | +67.566620 | 14 | Small G loss, neither color available |
