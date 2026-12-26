# Can one changing stellar component predict the infrared spectrum?

**The short-wavelength pattern ranked first in one reduction out of six.** With a fixed planet and transit chord, changing the area of one kind of stellar feature makes the reciprocal transit depths vary together in a specific way. The proportions across visits should be independent of wavelength, even with a complicated planetary atmosphere. We [estimated those proportions](direction.csv) below 2.5 µm and tested them on 22 longer-wavelength bins with four visits each. [Design and prior work](stellar.md)

The short-range pattern in the Espinoza reduction explained 86.4% of the weighted centered variation and emphasized Visit 104 (July). The relative visit weights were −0.273, −0.343, −0.248 and +0.864 for 001, 002, 003 and 104. We held these fixed but allowed each longer-wavelength bin its own intercept and amplitude. This tests a shared direction of change, not the absolute spectrum.

| Reduction | Constant across visits χ² | Frozen direction χ² | Rank in 24 orders |
|---|---:|---:|---:|
| Espinoza | 235.5 | 63.6 | 1 |
| Canas | 628.2 | 127.9 | 4 |
| Grant | 217.8 | 107.3 | 6 |
| Gressier | 311.7 | 164.1 | 10 |
| Long | 905.5 | 806.1 | 19 |
| Stevenson | 744.3 | 182.1 | 4 |

For the frozen direction 44 residual degrees of freedom remain. In the first reduction, the fraction of simulations with at least this much residual scatter was 0.035 using independent errors or 0.075 with correlation 0.4 between adjacent bins. Neither crossed the 0.01 warning threshold. For **every other reduction**, both estimates reached the smallest possible rank of 1/4,097. This could reflect multiple varying components, changes on the occulted chord or poorly modeled measurement errors. Only one reduction ranked first under each of two alternative choices of measurement scale. These are the same photons and the ranks are descriptive.

In the primary reduction, an additional independent direction with a sinusoidal spectrum of amplitude 100 ppm in the transformed coordinate was detected in 4,069/4,096 independent-error draws and 3,957 with correlated errors. At 50 ppm the counts fell to 1,074 and 677. Error propagation is linearized, and the synthetic spectrum is deliberately simple. [Scores and recovery](spectral_test.csv) · [Measured and predicted bins](bins.csv)

## Was July alone different?

In a [retrospective comparison](october.md) we allowed one visit to have arbitrary depths and required the other three to agree. July gave the smallest residual in **four** reductions, below the expected five. In Espinoza, July alone gave χ² of 72.8 against 63.6 for the full predicted pattern. With a free gray offset per visit this changed to 28.9 against 29.3. The direction measured at short wavelengths offered little beyond a single unusual visit and a constant offset. [Single-visit results](single.csv)

Removing July entirely left the prediction first among six possible orders in Grant and Gressier only. Those two first-place results survived dropping 22 and 21 of the 22 individual long bins, respectively. Espinoza ranked third and stayed below first on every deletion. The short and long spectra therefore do not support using a universal one-component correction across reductions. No planet-specific feature is established by this check. [Three visits](three.csv)

Visit IDs follow the published mapping [corrected during review](plan.md#visit-labels-corrected-during-independent-review). October is 002 and July is 104. The first version of the diagnostic's title misnamed the dominant visit. The [white-light test](findings.md) uses the same archive with a different observable.

Run `python spectrum.py`, `python transfer_spectrum.py`, `python dominant.py` and `python check_spectra.py` in this directory. The final script independently solves each regression for all 24 permutations and three conventions.
