# Can the two Trojan shadows trade area?

**No prediction repeated.** In 274 K2 ephemerides we could measure both expected shadows in at least seven orbits per half. If the combined depth is stable as the two shadows trade area, a larger leading dip should predict a smaller trailing one within the same orbit.

The [plan](plan.md) fixed the two times at ±1/6 of a cycle from transit and measured complementary fluctuations with −2 cov(L,T)/(var(L)+var(T)). A score of one means exact compensation. We required at least 0.4. The search used 105 confirmed planets and 169 candidates on 265 stars. We froze [five early choices](predictions.csv). All [later scores](checks.csv) missed the cut.

| Ephemeris | Early score | Later score | Later rank |
|---|---:|---:|---:|
| K2-108 b | 0.60 | −0.13 | 0.703 |
| K2-255 b | 0.52 | 0.20 | 0.185 |
| K2-151 b | 0.59 | 0.36 | 0.142 |
| EPIC 206215704.01 | 0.65 | −0.13 | 0.652 |
| EPIC 251304634.01 | 0.52 | −0.66 | 0.972 |

At K2-151 b the later means were a 243 ppm dimming and a 175 ppm brightening, inconsistent with two shadows. At K2-108 b the later score **improved** to +0.11 if we paired each leading window with the next orbit's trailing one. Moving both windows to [quarter phases](quarter.csv) gave three early choices among 274 usable ephemerides and no repeats. The ranks assume exchangeability within campaigns. Stellar evolution and spacecraft roll may violate that assumption. Aperture photometry, corrected photometry and catalog epochs can share the same measurements.

## Sensitivity

The [recovery test](recovery.csv) divided the total depth 10/90 or 90/10 at random each orbit, one test system at a time against the other observed rankings. We integrated the boxes over the cadence, then applied the same measurement and clipping to both pipeline flux products. These simulations exclude losses from the upstream pipeline, different libration phases, unstable ephemerides and unknown shapes. Only a modest fraction passed even at 0.5% depth.

| Combined depth | Confirmed | Candidates | Independent 10/90 choices at each point |
|---|---:|---:|---:|
| 0.1% | 16/105 | 21/169 | 0/274 |
| 0.5% | 35/105 | 56/169 | 0/274 |

## Reproduce

From `transitfront/` with the [project dependencies](../../requirements.txt), use [407 K2 files and catalog hashes](files.csv) and replay the [early selection](early.csv) before validation. Only timing, quality, campaign normalization and coverage enter selection from the later visits. The K2 catalog includes unconfirmed signals. [Published periods](selection.csv) sometimes evolve and can refer to other campaigns.

```sh
export OPENBLAS_NUM_THREADS=1
python archive.py lagrange
python lagrange/search.py
python lagrange/search.py --validate
```
