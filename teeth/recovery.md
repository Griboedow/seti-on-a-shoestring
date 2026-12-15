# A comb can be detectable even when its spacing is misidentified

**At a peak of 0.1% of the local stellar continuum per line, we recovered 38 of 64 unknown patterns at the correct spacing.** When we supplied the true phase and the nearest grid point, 52 of 64 passed. A bright comb could generate enough harmonics to displace its own fundamental from the shortlist. The two observed wavelength intervals also produced a characteristic family of extra peaks.

![Correct recoveries at each amplitude and the relation between the side peaks and the Fourier transform of the spectral mask](recovery.png)

## What entered the experiment

We [fixed the study](https://github.com/Griboedow/seti-on-a-shoestring/blob/1759796/teeth/recovery_plan.md) before inserting optical combs. Every run contained a single equally spaced set of narrow lines. We used four different spacings and offsets for each of the 16 velocity curves, placing the true delays off the search grid. Each run used exactly the same orbit and exposure integration to generate and to search for its pattern. That favourable assumption need not hold in nature.

We inserted the lines before continuum estimation, stationary-template subtraction, clipping, wavelength masking and the two-colour search. The later data were used only to score each selected phase and delay, as in the [stellar study](findings.md). The known-clock comparison skips selection but retains both later ranks, the factor of 48, both positive projections and the three control trajectories. A blind recovery requires selecting the fundamental among three competing peaks in the first time split, within three Fourier bins, and confirming that fitted phase and grid position in the second.

| Peak per line | Selected in first half | Confirmed blind | Only a harmonic confirmed | Confirmed with known clock |
|---|---:|---:|---:|---:|
| Zero | 0 | 0 | 0 | 0 |
| 0.01% | 5 | 5 | 0 | 6 |
| 0.03% | 15 | 13 | 0 | 22 |
| 0.1% | 42 | 38 | 3 | 52 |
| 0.3% | 58 | 57 | 5 | 63 |
| 1% | 60 | 60 | 4 | 64 |
| 3% | 60 | 60 | 4 | 64 |
| 10% | 59 | 59 | 5 | 64 |

Each row uses the same 64 artificial clocks on the same backgrounds. The 64 zero-strength cases cover just 16 distinct velocity searches across ten stars. In total there are 448 nonzero trials, 292 blind recoveries of the fundamental, 21 further detections of a harmonic alone and 335 passes at the known setting. These counts describe the chosen clocks. Treating them as 448 independent stellar systems would exaggerate precision.

[All runs](recovery.csv) · [Counts per amplitude](efficiency.csv) · [Generator and tests](recover.py)

## Why more light can give a wrong answer

One example at GJ 1132 b used a 65.16966 GHz spacing and a true delay index of 16089.94. At a 10% peak the three winning predictions were **48270, 64360 and 32180**. They are the third, fourth and second harmonics. All passed the later test. None recovered the fundamental. In this example the weaker 3% injection did recover it.

A different kind of ambiguity appeared in 101 of the 448 nonzero trials. Alongside the fundamental or a harmonic we also confirmed one or two peaks far from every integer multiple of the true delay. The [160 extra peaks](sidebands.csv) are highly clustered. Relative to the nearest multiple, **106 landed 116 or 117 bins away** after rounding.

We explored this offset after seeing it. In frequency space the two bands and masks multiply the input by a window. In delay space its Fourier transform creates copies of a strong peak. We [calculated the effect](verify.py) for a flat spectral window with just the stated wavelength boundaries and masks, without stellar spectra or a fitted orbit. Beyond the exclusion of 0.1 ps used to separate candidates, the largest [two-colour response](window.csv) occurs at **116 bins** and the next at 144. This explains a preferred scale for spurious repeats. It does not account for every offset or show that a particular stellar peak is instrumental.

The search had no surviving candidate in the actual 48 tests. For future searches it would be useful to fit the family of harmonics and the spectral window together before deciding how many independent patterns are present. An independent telescope with different wavelength coverage can provide an additional check, as in the [230-night follow-up](../prism/findings.md).

## Reproduction

Run the [main analysis](findings.md) first. The recovery script uses checkpoints under the ignored scratch folder. The last two commands check and plot the released tables without raw stellar spectra.

~~~sh
python recover.py
python verify.py
python efficiency.py
~~~
