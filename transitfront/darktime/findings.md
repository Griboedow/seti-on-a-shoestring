# A pulse during X-ray totality?

**No central peak met the threshold in either instrument.** We tested 11 eclipsing X-ray binaries with [Swift/BAT](bat.csv) at 15–50 keV and [RXTE/ASM](asm.csv) at about 1.5–12 keV. All 11 showed a clear test eclipse in BAT and nine did in ASM. IGR J17252-3616 and IGR J18027-2016 failed the ASM eclipse check.

The [prediction](plan.md) was a persistent source visible from outside the eclipse, brightening near its center while the compact object was hidden. The archives provided 1,310,115 accepted measurements in disjoint eras. We fit the eclipse clocks on even nominal orbits in each instrument. The [odd-orbit test](comparison.csv) had 10,975 BAT and 12,805 ASM exposures wholly inside the respective center windows. The largest positive center-minus-flank excesses reached only 0.72 jackknife errors for SMC X-1 in BAT and 1.20 for XTE J1855-026 in ASM. The threshold was three errors in each. We found no positive peak above three errors after [allowing a quadratic profile](smooth.csv) either.

## A control exposes a timing trap

One of 44 displaced checks passed. In ASM, **Her X-1** appeared 6.75 jackknife errors brighter at a position 0.40 eclipse half-widths early. Its fitted ASM eclipse spans the widest box tried. The fitted periods agree between instruments, but the ASM box center falls 0.056 cycles earlier. The asymmetric soft-band profile can pull a box away from the deepest part of eclipse.

![Her X-1 test observations in two bands folded on the BAT ephemeris. The displaced ASM control lies before the sharp drop.](hercules.png)

The [profile](hercules.csv) shows the displaced control before totality. Its left flank samples a broad dip and its right flank samples the deep eclipse. For a descriptive check we extrapolated the BAT clock and width into the earlier ASM observations. The new ASM central contrast was +0.010 ± 0.051 counts/s. These diagnostics leave the original scores unchanged. Absorption, scattering and a changing orbital clock are ordinary complications. The data cannot establish the exact conjunction phase at every epoch.

## Recovery

Center windows span 0.86 to 11.28 hours. The [injections](recovery.csv) add a uniform pulse of this duration with amplitude expressed as a fraction of each band's independently measured calibration eclipse depth. Requiring both instruments greatly restricts coverage.

| Amplitude | BAT | ASM | Both | Both with a 0.10 half-width delay |
|---|---:|---:|---:|---:|
| 5% | 2 | 3 | 2 | 1 |
| 10% | 6 | 3 | 3 | 3 |
| 25% | 7 | 4 | 4 | 4 |

Of 11 systems, only Vela X-1 and 4U 1700-377 passed both tests with a 5% insertion. [Implementation details](checks.md) cover exposure overlap, the jackknife, clipping and displaced windows. The simulations assume emission tied to each measured box and retained in both eras. Error estimates omit clock uncertainty. The results constrain neither narrow isolated flashes nor pulsations at other energies. A displaced peak alone could be ordinary orbital structure.

## Reproduce

From `transitfront/` with the [project dependencies](../../requirements.txt), retrieve the [BAT](bat_files.csv) and [ASM](asm_files.csv) archives from NASA HEASARC. Hash checks reject updated files. The source coordinates match the headers to 0.001°. ASM files contain SUM-band dwells with recorded TT midpoints. BAT times are start times in mission seconds. We corrected both at the geocenter. The [BAT clocks](bat_clocks.csv) and measurements were frozen before retrieving [ASM](asm_clocks.csv).

```sh
export OPENBLAS_NUM_THREADS=1
python darktime/test_estimators.py
python darktime/get.py
python darktime/search.py
python darktime/get.py --asm
python darktime/search.py --asm
python darktime/diagnostics.py
python darktime/hercules.py
```
