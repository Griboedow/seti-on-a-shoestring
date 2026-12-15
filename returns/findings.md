# What if another star's reference field contains the signal?

**No steady line or short burst returned at its predicted frequency.** We searched 1,518 pairs of radio observations of 188 stars. Of these, 115 served only as reference fields in the eligible scans. The two persistent first-epoch lines both belonged to families seen in other sky directions. One family allowed us to [predict ten weak lines missing from the hit list](../offset/findings.md).

![Later frequency ranks and recovery of artificial bursts of different durations](replay.png)

## Search across dates

[Enriquez et al.](https://arxiv.org/abs/1709.03491) used alternating pointings to look for signals toward nearby stars. We treated every qualifying named comparison direction as a possible source in its own right. We allowed a source to transmit on only one visit per date. We required a clock stable enough that observer motion predicts both the change in frequency across dates and its slope within each scan. This favors an emitter with little additional acceleration. The [plan and schedule](https://github.com/Griboedow/seti-on-a-shoestring/blob/6bdac0b/returns/protocol.md) specify the cuts.

The [released hit list](https://seti.berkeley.edu/lband2017/downloads.html) has 28,858,709 rows. Several scan pairs reuse the same data. The counts below are cumulative. A nearby-direction veto applies separately at each epoch. Both epochs must have at least two eligible comparison scans within 1,900 seconds in absolute time, at least one degree away. Those comparisons can fall on either side of the visit.

| Requirement | Hit pairs | Scan pairs | Stars |
|---|---:|---:|---:|
| Both S/N ≥25 and frequencies agree with the sky prediction within 15 Hz | 60,683 | 1,511 | 187 |
| Both drifts within 0.020 Hz/s of predicted motion | 1,267 | 83 | 17 |
| No second hit within 2 kHz in either scan | 36 | 23 | 8 |
| No hit within 600 Hz in other directions near each visit | 0 | 0 | 0 |
| Outside the suppressed frequency region | 0 | 0 | 0 |

In 51 of 1,998 [translated predictions](translations.csv) at least one star survived. The actual count of zero had upper rank 1. Reversing the velocity change gave one [control match at HIP 30568](reverse.csv), rank 0.0285. Its second frequency missed the physical prediction by over 45 kHz. At each frequency over 1,700 other field labels have hits within 5 kHz. This control illustrates how an apparent agreement can occur among many lines.

Of 388,608 simulated stable pairs placed across the archive away from the band edges and suppression region, 378,904 passed the motion tolerances, 366,738 also passed isolation and 361,405 passed the comparisons. This 93.0% survival assumes **both detections entered the hit list**. It says nothing about completeness of that original detector.

[Observation pairs](pairs.csv) · [Visits](visits.csv) · [Comparisons](directions.csv) · [Cuts per pair](funnel.csv) · [Survivors](matches.csv) · [Simulated pairs](injected.csv)

## Would a second transmission below the catalogue threshold be visible?

From 876 qualifying first-date hits we [fixed eight choices](https://github.com/Griboedow/seti-on-a-shoestring/blob/f9c6a83/returns/predictions.csv) without using their second-date matches. We ranked low previous occupancy in other directions first. Four stars had been used only as references. All 48 [archived power spectra](archive.csv) were available, covering each star twice with two other directions at each visit. Each cutout has 16 time rows and 131,072 native frequency channels. The archived spectra have two distinct grids of roughly 18 seconds by 2.8 Hz.

The [steady test](pixel_test.md) compared a clipped, drift-matched line score with 2,550 translated tracks. Each placement had the same freedom to move by up to five native channels. Both signal and contrast against the stronger comparison had to rank within 0.05/8 on each date. We also required two thirds of rows positive and neither comparison field in its top 1%. A first-date hit is a consistency check on selected data. The later date is the test of recurrence.

Only HIP 53350 and HIP 54426 passed the steady test on their first date. At the second date the best signal rank was 0.0686 at GJ 380, with contrast rank 0.1623. None passed. In [injections into the later spectra](recovery.csv), steady Gaussian lines with peaks of 0, 0.5, 1, 2 and 4 local noise scales passed in 2, 88, 693, 1,002 and 1,002 of 1,024 placements respectively. These are counts after the comparison and row-sign cuts.

[First-date list](early.csv) · [Forecasts](predictions.csv) · [Cutout hashes](blocks.csv) · [All steady results](checks.csv)

## What if transmission lasts just one time row?

Removing clipping revealed [brief concentrations of power](neighborhood.csv) near some early hits. After seeing the steady results we [specified a second test](https://github.com/Griboedow/seti-on-a-shoestring/blob/c7beb2c/returns/bursts.md) on the same spectra, allowing 1, 2, 4 or 8 consecutive rows anywhere in the scan. The reference distribution includes the search across all four durations. Six of eight passed on their first date. **None passed on the second.** HIP 53350 had the strongest later rank at 0.0760, versus the 0.00625 cutoff. On several first dates all four durations tied at the same rank. The first listed winning duration is not a measurement of burst length.

At a peak of ten local noise scales for one row the new test recovered 754 of 1,024 injected bursts, compared with 117 for the steady test. At eight rows the difference narrowed to 880 versus 849. With zero added power, five positions passed the burst test and two passed the steady one. The new test has a blind spot at HIP 85365. There it recovered none of the 128 four-row trials even at a peak of 30 scales. The strong competing structure in this band makes rankings difficult. Missing a line here supplies little information.

[Burst ranks by duration](bursts.csv) · [Direct comparison of injections](burst_injection.csv)

## Two apparent successes on the first date

* **HIP 53350** had no earlier hit within 5 kHz in any other pointing. A second line one coarse channel away predicted its brightness and curved frequency track. The same quantitative [copy test](../offset/findings.md) passed for ten other stars observed in different runs.
* **HIP 54426** had a line at 1,128,980,117 Hz. We found [21 hits](orders.csv) near integer multiples of 999,982.39 Hz in the same scan. Before extracting the strong line near 1,125 MHz we fixed the multiplier **1129/1125**. Its measured trajectory predicted the weak peak to within one native channel on all 16 rows. In the neighboring observation of HIP 42189, 28.93° away, the predicted power was positive on 13 of 16 rows and ranked 5th of 2,551. At HIP 53350, 3.12° away, it ranked 26th, just outside the specified 1% threshold. All 16 upper-reference peaks exceeded seven local noise scales in each scan. Only the original direction was required to follow the extrapolated catalogue slope. The comparison test used the actual measured clock there. These findings are consistent with a shared interfering signal.

[Clock predictions and results](clock.csv) · [Individual integrations](ticks.csv) · [Similar families around published candidates](../ridges/findings.md)

## Reproduction and limits

Start with the reduced [Green Bank survey](../network/findings.md) and its scan table. From this directory run `python observe.py`, `python select_lines.py`, `python match.py` and `python reverse.py` to reproduce the catalogue search. Then run `python blocks.py`, `python confirm.py`, `python diagnose.py`, `python bursts.py`, `python clock.py` and `python plot.py` in order. Retrieval uses bounded range requests to [Breakthrough Listen](https://seti.berkeley.edu/opendata/). Cached cutouts and control arrays stay in the local scratch directory. The hit list and comparison directions had also been used for other research here. The targeted pixel checks use publicly timed forecasts, with the short-duration search added after the initial results.

These tests cannot rule out a signal that changes frequency, accelerates, transmits at other times or has an unmodeled waveform. None of the observed candidates requires a transmitter at a distant star.
