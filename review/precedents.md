# What was already known about these two stars?

**27 December 2026** · [Project](../README.md) · [Detector checks](../resolve/README.md) · [Skipped searches](../SKIPPED.md)

**Neither case warrants a discovery report.** Both have public precedents. The narrower tests below reuse the original observations. Neither reanalysis identifies a technosignature.

## LHS 1817

[Winters et al., §4.2.1](https://arxiv.org/abs/2004.11225) measured the 7.44-hour orbit and optical modulation. [O’Brien et al.](https://arxiv.org/abs/2607.11320) detected the white dwarf in the ultraviolet. **WISE had already flagged possible infrared variability.** The individual releases matter.

| NASA/IPAC source records | Source designation | `var_flg` | Interpretation |
|---|---|---|---|
| [March 2010, All-Sky](https://irsa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+designation%2Cvar_flg%2Ccc_flags%2Cw2mjdmin%2Cw2mjdmax+FROM+allsky_4band_p3as_psd+WHERE+CONTAINS%28POINT%28%27ICRS%27%2Cra%2Cdec%29%2CCIRCLE%28%27ICRS%27%2C91.3742249%2C60.8206233%2C0.001%29%29%3D1) | J060529.80+604914.5 | `1593` | W3 (12 µm) scored 9. W2 scored 5. |
| [September 2010, 3-Band Cryo](https://irsa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+designation%2Cvar_flg%2Ccc_flags%2Cw2mjdmin%2Cw2mjdmax+FROM+allsky_3band_p3as_psd+WHERE+CONTAINS%28POINT%28%27ICRS%27%2Cra%2Cdec%29%2CCIRCLE%28%27ICRS%27%2C91.3742249%2C60.8206233%2C0.001%29%29%3D1) | J060529.83+604914.1 | `09nn` | W2 (4.6 µm) scored 9. W3 was unassessed. |
| [Combined AllWISE](https://irsa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+designation%2Cvar_flg%2Ccc_flags%2Cw2mjdmin%2Cw2mjdmax+FROM+allwise_p3as_psd+WHERE+CONTAINS%28POINT%28%27ICRS%27%2Cra%2Cdec%29%2CCIRCLE%28%27ICRS%27%2C91.3742249%2C60.8206233%2C0.001%29%29%3D1) | J060529.81+604914.2 | `1442` | W2 and W3 both scored 4. |

The links return CSV within 3.6 arcseconds of the AllWISE position. The [four characters](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec2_2a.html#var_flg) follow W1 through W4. A 9 is the highest variability flag. All three rows have `cc_flags=hh00`, warning of possible scattered light in W1 and W2. [IRSA cautions](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec7_3ci.html) that contamination can inflate the variability flag. The flags establish neither a period nor a physical cause.

We checked the [earlier bibliography and aliases](../longwave/findings.md#coverage-and-prior-work), including G 249-36, LP 86-173 and Gaia DR3 1005873614080407296. The [VarWISE](https://irsa.ipac.caltech.edu/data/WISE/VarWISE/overview.html) searches returned no [Pure](https://irsa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+designation%2Cra%2Cdec+FROM+varwisepure+WHERE+CONTAINS%28POINT%28%27ICRS%27%2Cra%2Cdec%29%2CCIRCLE%28%27ICRS%27%2C91.3742249%2C60.8206233%2C0.0083333333%29%29%3D1) or [Extended](https://irsa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+designation%2Cra%2Cdec+FROM+varwiseext+WHERE+CONTAINS%28POINT%28%27ICRS%27%2Cra%2Cdec%29%2CCIRCLE%28%27ICRS%27%2C91.3742249%2C60.8206233%2C0.0083333333%29%29%3D1) entry within 30 arcseconds. Those catalogs use later NEOWISE data, so their coverage excludes the original 2010 visits.

**What our work adds.** We [measured the 2010 amplitudes at the published orbital frequency](../phase/findings.md) and [compared later visits](../resolve/direct/findings.md). Both early visits were already known when we compared them. [Other periods fit](../pair/clock/findings.md) and the late result [depends on which scans survive](../resolve/dilution/findings.md). We found no earlier report of this exact comparison in the sources checked. Priority remains uncertain. A repeat with an independent, unsaturated infrared instrument over a full orbit would change the assessment.

## HD 139139

[Rappaport et al., §4](https://arxiv.org/abs/1906.11268) reported the 28 dips of EPIC 249706694 and checked neighboring stars, centroids and difference images. [Breakthrough Listen](https://arxiv.org/abs/1910.03711) found no qualifying narrowband signal at Green Bank. Its [Exotica catalog](https://seti.berkeley.edu/exotica/) lists [source 697](https://seti.berkeley.edu/exotica/BL_Exotica_20E_Notes.pdf#page=207) among astronomical anomalies in [Table C1](https://arxiv.org/pdf/2006.11304#page=58). [CHEOPS](https://arxiv.org/abs/2310.10332) found no dips deeper than 150 parts per million in its later visits.

A [public K2 reanalysis](https://mysteriesdept.com/mysteries/hd-139139-random-transiter/sessions/SES0DD2HD6KQY7P/session-1-the-2025-tess-data-searched-and-the-k2-dips-put) already compared the two stars and a column fault. Its conclusion about star B changed with the assumed image profile and position.

**What our work adds.** We excluded the saturated column and [calibrated the expected shape changes using nearby stars](../resolve/position/findings.md). Six of eight stellar images had enough sensitivity to test the hypothesis that all dips came from B. Only two also passed the full-image consistency check. Both disagree with that hypothesis. We still cannot separate dimming on A from a local fault. A new dip seen by independent cameras that resolve the pair would address that question.

[Candidate review](README.md) · [All results](../RESULTS.md)
