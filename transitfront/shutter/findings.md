# Does one star account for a binary's fading?

**No prediction passed.** The most conspicuous change persisted during primary eclipse. In OGLE-SMC-ECL-07482, flux away from eclipse fell by 7.0%. The light remaining in eclipse also fell by 7.0%. A screen affecting only a completely hidden star would leave the minimum unchanged.

## The leading system

The [plan](plan.md) used deep eclipses as a shutter. We compared the epochs before and from HJD 2458000, measuring each flux in units of catalog maximum. The top-ranked system on odd nights missed the condition for a stable eclipse minimum. Its change there was 36% of the out-of-eclipse loss, against a 35% ceiling. On the reserved even nights that fraction reached **67%**.

For context, [pooling nights after the test](profile.py) gives the following check on the leading star.

| I-band flux | Earlier | Later |
|---|---:|---:|
| Quadrature | 1.0044 | 0.9341 |
| Primary eclipse center | 0.4756 | 0.4422 |
| Center prediction for one completely hidden component fading | | 0.4756 |
| Center prediction for a common fractional decline | | 0.4423 |

There were only 16 and 8 center nights, with estimated errors of 0.0057 and 0.0097 on the medians. The apparent precision of the last match is coincidental. [Matching nearby phases](profile.csv) also gives losses at other longitudes, ranging from about 5% to 11% by phase bin. Uniform attenuation alone may miss part of the variability. Partial eclipses, changing spots, calibration and dust remain possible. The [catalog remarks](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/smc/ecl/remarks.txt) had no entry for this star when checked.

## What could be tested?

Of 1,404 selected systems in the Small Magellanic Cloud fields, 998 had enough discovery coverage and 211 were eligible for ranking. Membership in the galaxy is not assumed. [Only two of six predictions](predictions.csv) met the initial signal and stability cuts. Their estimated losses of the hidden component fell from 6.7% to 1.2% and from 14.6% to 3.3% on reserve nights. Both lacked the required V coverage. Across all six, five had reserve I support and three had V support. None passed the [I checks](checks.csv). The [separate phase measurements](windows.csv) use the same ephemeris and telescope, so alternate nights do not eliminate shared systematics.

[Injection tests](recovery.csv) used 878 systems with initial I depth at least 0.25. We reduced the later quadrature fluxes by a fraction of each band's initial depth and held mid-eclipse flux fixed. We kept observed scatter, trends and uncertainties. A control reduced all phases proportionally. Each insertion competed against the unchanged other rankings. These are idealized window tests conditional on observed depths and sampling.

| Loss of primary light | Recovered | Common dimming passing instead |
|---|---:|---:|
| 10% | 145/878 | 22/878 |
| 25% | 361/878 | 26/878 |

Only 527/878 had coverage in both reserve sets. The controls show why passing would still need scrutiny.

## Reproduce

Data from [Głowacki et al., Acta Astronomica 74, 241](https://arxiv.org/abs/2503.15596), [OGLE-IV SMC eclipsing binaries](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/smc/ecl/). From `transitfront/` with the [project dependencies](../../requirements.txt), run the commands below. The [input list](files.csv) checks the catalogs and the public photometry archive by hash. The last descriptive check also retrieves the current remarks.

```sh
python archive.py shutter
python shutter/search.py
python shutter/search.py --validate
python shutter/profile.py
```
