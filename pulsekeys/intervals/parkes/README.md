# What does Parkes see in the same direction?

**The target spin is visible. The neighbouring spin does not stand out.** The first Parkes P574 search-mode recording pointed directly at J1643−4505 has a sharp peak at the same phase in both halves. Near the frequency of J1644−4559 the highest score lies below the median comparison maximum.

| Frequency sought | Best trial, Hz | Harmonic score | Control median | Control maximum | Rank of 65 | Peak bins in halves |
|---|---:|---:|---:|---:|---:|---:|
| J1643−4505 | 4.21217 | 70.79 | 24.03 | 33.65 | 1 | 15, 15 |
| J1644−4559 | 2.19857 | 19.68 | 24.13 | 31.30 | 61 | 41, 7 |

The [plan](plan.md) fixed a frequency check in one independent recording. The two halves use the frequency fitted to the full recording. Peak bins run from 0 to 63. The trial near J1644−4559 is a maximum of a noise-like search and gives no period measurement. The ranks describe this local background. They are not calibrated global detection probabilities.

This observation used a different beam pattern, epoch and backend from MeerKAT. It cannot establish how the other pulsar might enter a MeerKAT beam. The test only checks two spin frequencies. It does not repeat the variable-interval search.

## Input and reduction

The [CSIRO P574 data collection](https://doi.org/10.4225/08/56FBDFDF72087) contains the [raw file](https://data.csiro.au/dap/ws/v2/collections/14140/downloadfile?fileName=/raw/bpsr140728_083913_beam01.sf) of 28 July 2014 at 08:39:13 UTC. The [Parkes TAP service](https://data.csiro.au/psrdavo/tap/examples) returned 15 raw target recordings. Only the earliest entered this check.

```sql
SELECT * FROM psrda.pulsar_obs
WHERE src_name='J1643-4505' AND obs_mode='SEARCH' AND obstype='raw'
ORDER BY date_obs
```

The [manifest](manifest.json) records the source address and SHA-256. We decoded unsigned two-bit summed intensity at 64 μs in each of 1,024 channels. The [reduction](reduce.py) checked all 1,930 row times. All 855 selected channels passed the weight and noise criteria in every row. The 1.024 ms samples were shifted by the nearest integer delay relative to 1518.914 MHz. The common interval is 252.416 s after trimming 540 bins. The chosen dispersion measure of 478.6 pc cm⁻³ agrees with [J1643−4505](https://academic.oup.com/mnras/article/435/2/1610/1043231) and is close to [478.66 for J1644−4559](https://academic.oup.com/mnras/article/504/1/228/6189683). See [reduction statistics](reduction.json).

Each trial uses the nearest Fourier bin to each of the first 16 spin harmonics after padding to 2,097,152 samples. The spin grid is spaced by 0.00005 Hz within each ±0.0015 Hz window. The [results](results.json) include individual powers, folded profiles, and maxima in order of target, 32 negative offsets and 32 positive offsets, each side in steps of 0.008 Hz. The observations use the telescope time frame. No barycentric timing solution was fitted.

## Sensitivity

In each of the 64 comparison windows we added a Gaussian pulse train at the window centre with random phase and 8 ms full width at half maximum. We reused that phase across peak amplitudes, retained the original harmonic normalization and compared the modified maximum against the other 63 unmodified comparison maxima.

| Injected peak in units of series standard deviation | Near 4.21 Hz | Near 2.20 Hz |
|---:|---:|---:|
| 0.025 | 1/64 | 3/64 |
| 0.05 | 11/64 | 5/64 |
| 0.10 | 62/64 | 32/64 |
| 0.20 | 64/64 | 64/64 |

Weak or broadened pulses can escape this check. These additions to the reduced series reuse one background and omit beam attenuation, scintillation, propagation, digitization and preprocessing losses. They cannot bound the incident flux from the neighbouring pulsar.

## Replay

Run `python verify.py` here with NumPy and SciPy to replay the frequency and injection tests from [retained intensity](intensity.npz) and verify the 32 selected Fourier coefficients by direct summation. Run `python reduce.py` with Astropy and Requests to fetch or verify the 1,051,646,400-byte original in the ignored cache and rebuild the series. Then run `python search.py` to replace the results.
