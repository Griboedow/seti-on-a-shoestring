# Kepler saw no persistent counterpart

Four of the five [TESS forecasts](protocol.md) were testable in 2009–2013. All four estimates were negative. **All four simulated flashes at the early TESS brightness passed at their exact phase.**

| Planet | TESS peak, ppm | Kepler median, ppm | Positive quarters |
|---|---:|---:|---:|
| Kepler-25 b | 193 | −4.05 | 4/17 |
| Kepler-403 d | 1,293 | −0.06 | 8/17 |
| Kepler-1130 b | 381 | −9.79 | 5/17 |
| Kepler-134 c | 343 | −1.62 | 6/14 |
| Kepler-1193 b | 604 | Masked | — |

The wider Kepler cadence margin overlapped the last predicted window by 4.94 minutes. We kept it excluded. Across 60 permitted orientations per planet, [recovery](sensitivity.csv) was 127/300 at 10 ppm and 300/300 at 30 ppm. These are tests of a fixed phase, width and contrast. Half-hour integrations, different passbands and changing geometry limit the comparison.

[Timing checks](clocks.csv) show why actual orbital stability matters. The two published clocks for Kepler-25 b diverge by 4.86 hours at the end of our TESS interval, longer than the predicted pulse. The composite radius ratio also changes some predicted durations substantially.

Run `retrieve.py` and `analyze.py` using the [survey](../facets/findings.md) inputs. [86 files](manifest.csv) · [Measured peaks](observed.csv) · [Quarters](quarters.csv) · [Injections](injected.csv)
