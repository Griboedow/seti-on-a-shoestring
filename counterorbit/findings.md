# Six orbits clear the sensitivity cut

**Stopped before retrieving infrared positions.** The [plan](protocol.md) required ten systems. Of 4,618 Gaia solutions, 3,763 met the brightness cut and 3,743 passed precision cuts. Just six could distinguish a reversed orbit of equal size from zero in both halves of the survey under our assumptions.

[Forecast](forecast.csv) for 10–11 nominal visits per half, after allowing for position, motion and scan direction.

| Assumed error per visit (mas) | 10 | 15 | 20 | 25 | 30 |
|---|---:|---:|---:|---:|---:|
| Systems above threshold | 130 | 19 | 6 | 2 | 2 |

The 20 mas assumption comes from [70 mas per exposure](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1d.html) divided by √12. Correlated errors, saturation and discarded scans could reduce sensitivity. No system has a measured reversal from this test.

Run [forecast.py](forecast.py) and `python -m unittest test_forecast`.
