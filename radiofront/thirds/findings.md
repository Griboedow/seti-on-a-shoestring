# Three radio sweeps per stellar rotation

**The two sky regions disagreed.** We expected a rotating set of three equally spaced beams to bring detections back every third of the rotation period measured optically. In one region those clocks did worse than the clocks of similar stars. In the other, the advantage fell short of our [threshold](plan.md).

| Right ascension | Stars | Visits | Timed visit pairs | Contrast against swapped clocks | Swap p |
|---|---:|---:|---:|---:|---:|
| Below 180° | 78 | 3,950 | 6,052 | −0.0279 | 0.883 |
| At least 180° | 70 | 3,991 | 3,545 | +0.0570 | 0.0876 |

We matched optical rotations to 887.5 MHz ASKAP detections and upper limits. For each [star](scores.csv), we centered its binary detection record and took the product on each sufficiently close pair of visits. We correlated those products with the predicted phase agreement at three sweeps per rotation and subtracted the mean correlation for one and two sweeps. Each pair of stars used the same visit pairs under both assignments of their clocks. We required p ≤ 0.01 and agreement stronger than **both** lower harmonics in each sky region. [All scores and period perturbations](results.csv)

## How much information survived?

The 2,099 catalogue entries included 1,229 with TESS rotation estimates. Of 1,136 unambiguous radio matches with usable measurements at the selected band, only 148 retained a matched clock and sufficient timing precision and coverage. Just 71 of these stars had any total-intensity detection among the selected visits, and 18 had a timed pair with both visits detected. Circular polarization is especially sparse. Of 46 pairs with both signs measured, 42 were on SRSC 00248. The signed analysis counts a missing detection as zero and conveys little about polarity changes.

In [simulations](recovery.csv) we made each 20%-duty sweep fully detectable, with three sweeps per spin. At every star, this pattern passed both regions in 59/64 trials, or 58/64 with simulated optical period errors. At a random fifth of the stars it passed **0/64**. One or two sweeps per spin passed 0/64 each. This test misses even strong signals confined to a minority. The survey already selected radio emitters. Ordinary magnetospheric structure can mimic periodic visibility. Neither the simulated detectability nor the conditional swap test measures the prevalence of transmitters.

## Replay

Run `python search.py` and `python verify.py` here in the [project environment](../../requirements.txt). The [visits](visits.csv.gz) store time in seconds from 2020-01-01 UTC, one-based radio table row numbers, optical periods, I detection flags and detected V signs. Run `python reduce.py` first to rebuild them from three checked source tables (~45 MB).

Derived from Driessen et al., [SRSC v1](https://doi.org/10.1017/pasa.2024.72) and [v2](https://arxiv.org/abs/2612.12280), [Zenodo data](https://doi.org/10.5281/zenodo.23875628) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and [Boyle et al., TARS](https://doi.org/10.3847/1538-4365/ae6657).
