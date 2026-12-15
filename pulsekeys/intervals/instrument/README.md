# A second pulsar in the J1643−4505 observation

**The extra pulse closely matches nearby J1644−4559.** Its apparent period in May was 455.069 ms. The shape agrees with a separate November observation of J1644−4559 at a correlation of 0.986. The signal crosses the target's full rotation, including the windows before and after the main pulse. This provides a natural source of the dependence seen in the [interval search](../protocol.md). These diagnostics followed the result and carry no independent detection significance.

![The profile of the extra pulse closely follows the neighboring pulsar. A bright vertical stripe appears across all 16 sectors of the target rotation.](neighbor.png)

## What the archive measures

We used the [Thousand Pulsar Array single-pulse census](https://doi.org/10.5281/zenodo.18980772) of Michael Keith, Patrick Weltevrede, Aris Karastergiou and Simon Johnston (2026), released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived tables and figure use calibrated Stokes I in the archive's single frequency-averaged channel.

| MeerKAT pointing | UTC start | Rotations | DM (pc cm⁻³) | Period from timestamps (ms) |
| --- | --- | ---: | ---: | ---: |
| [J1643−4505](../data/catalog.csv) | 2019-05-20 23:56:44 | 838 | 479.60 | 237.3920 |
| [J1644−4559](comparison.csv) | 2019-11-01 08:58:44 | 460 | 478.65 | 455.1048 |

The PSRFITS positions are 0.915° apart. The dispersion measures used in processing are close enough for a second pulse to remain recognizable after averaging over frequency. [Parkes monitoring, Table A1](https://academic.oup.com/mnras/article/501/3/4490/6043219) lists flux densities of 0.43 and 324.82 mJy respectively. Even a small response away from the beam center could matter. We cannot infer the beam gain or establish where in the signal path the contribution entered from these frequency-averaged profiles.

The May file has constant positive weights of 645 and 123 excised channels. Its subintegration centers deviate by less than 0.7 μs from a linear fit. The [archive directories](../../data/archives.csv) place other starts at 23:52:47 for J1716−4711 and 00:00:34 the next day for J1643−4550. Those are different observations. We used no intensities from them.

## Frequency and shape checks

1. Subtract the time mean in each of 1,024 phase bins and a running 33-rotation mean of the off-pulse baseline. For the spectrum retain the 866 off-mask bins per rotation, setting the rest to zero. Read the result in time order at the fitted target period divided by 1,024. The [strongest Fourier peak](diagnostic.json) above 0.5 Hz is near **2.197 Hz**. The independent frequency spacing is 0.00503 Hz. Eightfold zero padding interpolates this grid.
2. After identifying the neighbor, use its [published approximate period](https://academic.oup.com/mnras/article/429/1/688/1025310) of 0.455060 s. Find local maxima within about 0.012 Hz of each of the first [32 harmonics](harmonics.csv). Refine each by quadratic interpolation of power and fit frequency against harmonic number through zero, weighting by squared amplitude. The estimated fundamental is **2.197469 Hz**. Repeating the fit in each half gives periods of 455.0672 and 455.0694 ms. This split measures sensitivity to the interval used, without assigning a formal error bar.
3. The sixth harmonic at 13.185 Hz aliases to +0.130 cycles per rotation when sampling once per target spin. A 50 Hz tone also aliases close to this rate in magnitude. In the full phase data the strongest amplitude within 0.025 Hz of 50 Hz is only 0.0061 off-bin standard deviations. The sixth harmonic is 0.0763 and the fundamental 0.1012. A terrestrial 50 Hz comb fits the full data poorly.
4. Fold the May off-mask samples at the estimated rate using each recorded subintegration time plus the within-rotation bin offset. Only relative phase matters. Average the November profiles and allow a single circular shift of 54 out of 256 bins for the [shape comparison](profile.csv). Pearson correlations at that shift are 0.982 and 0.981 for the May halves. Estimating both frequency and shift on the first half gives 0.983 in the second. Repeating the full comparison at 1,024 bins with a new shift gives 0.977. The figure centers the peak and scales each profile from its median to its maximum.
5. Using the full fitted frequency, take the peak of the first half's off-mask fold at 128 bins. In the second half compare three bins around that peak with the same width half a cycle away. All [16 sectors](sectors.csv) of target phase show a positive difference, 0.99–1.44 times the off-bin standard deviation. These amplitudes describe effect size only. The [phase map](map.csv) uses all phase bins, including the main pulse.

## Annual timing check

The November comparison period exceeds the May extra period by 78.84 parts per million. We used the [MeerKAT timing reference position, §2.2.2](https://doi.org/10.1017/pasa.2020.19), each observation's midpoint and the November PSRFITS direction. Astropy's built-in solar system ephemeris and offline Earth orientation data give line-of-sight velocity corrections of +7.919 and −16.188 km/s. Multiplying each apparent period by 1 + v/c reduces the difference to **−1.57 parts per million**, smaller than the spread of the two May half fits. This is a consistency check. It ignores spin evolution and makes no attempt to connect individual rotations between epochs.

## Reproduction

Run in this directory with the [project environment](../../../requirements.txt). The table audit and figure work offline with the committed files.

```text
python verify.py
python figure.py
```

For a full replay, the first command verifies the two cached ranges or downloads them. The 3,344,707-byte November range has separate provenance and was used only for the shape and timing checks. Both recordings undergo the [same native checks](../data/README.md).

```text
python comparison.py
python diagnose.py
python verify.py
python figure.py
```
