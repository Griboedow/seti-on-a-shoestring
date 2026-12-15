# MLc1 did not repeat where we predicted it

On 5 June 2016, about 2.91 days after the [original observation](../fastdrift/README.md), Green Bank pointed at HIP 13402 three more times. **All three target responses at the predicted sky frequencies were negative.** The most conspicuous positive response arrived while the telescope was looking 8.11° away. The original source remains unidentified.

![Forecast tracks and the six later exposures](later.png)

## Two clocks, two predictions

A repeat locked to the distant sky should have moved up by 4,787–4,791 Hz between the two observing dates due to the motion of the receiver. A local repeat should have stayed at the original frequencies. We assumed the same sequence of three sweeps at the midpoints of the three visits. We [published the exact frequencies and rates](https://github.com/Griboedow/seti-on-a-shoestring/blob/6fdf5a0/revisit/tracks.csv) before reading this block of the later spectra. The [test](protocol.md) uses the resolved Gaussian widths of the original line and translates the pattern in integer multiples of 1 kHz to preserve the phase of a known background.

| Pointing | Sky-frame replay | Receiver-frame replay |
|---|---:|---:|
| HIP 13402, first | −0.02% | +0.31% |
| HIP 11915 | +1.36% | −0.52% |
| HIP 13402, second | −1.66% | −0.78% |
| HIP 12005 | +0.43% | −0.98% |
| HIP 13402, third | −0.27% | +1.10% |
| HIP 12038 | +2.68% | −0.35% |

These are signed filter responses in units of the receiver background. Negative values are common in noise. No absorption is inferred. The sky replay's weakest target response and target-minus-comparison contrast gave upper ranks of 0.980 and 0.993. The receiver replay gave 0.641 and 0.050. Both failed.

## The interesting feature is in the last comparison

At HIP 12038 the response was positive in 13 of 16 integrations and exceeded all 456 translated controls. An exploratory fit within 500 Hz and rates from −3 to +3 Hz/s preferred −0.95 Hz/s at +8 Hz from the prediction, close to the extrapolated −1.10 Hz/s. A stationary profile at the exact same centre gives just +0.87%. The predicted comparison was extrapolated beyond the three visits. The coincidence deserves context. This was the largest single response among **twelve** choices. Taking the maximum over all twelve at every offset, **26/457** placements reached that response, or **10/457** after standardizing each series by its own median and robust scatter. The data do not establish that this feature shares an origin with the first date. It cannot corroborate a source at HIP 13402.

## What should have been detectable?

At 456 alternate placements we inserted target signals with the three previously measured peak amplitudes, 9.20%, 11.65% and 4.88% above the receiver background. The sky-frame replay passed in **445** cases at full strength, 445 at half strength and 398 at a quarter. Without any inserted line, three passed. For receiver-frame replay the corresponding counts were 444, 441, 369 and two. The comparison veto can reject an otherwise perfect artificial signal. The placements overlap and this is a test of a particular timing convention. A different chirp, orbital phase or duty cycle remains possible.

## Reproduction

Run `python forecast.py`, `python collect.py`, `python score.py`, then `python inspect_line.py` in this directory. The [archived records](../offcheck/archive_index.csv) identified by MLc7 give the six 5 June files, where that candidate occupies a different band. We requested only selected byte ranges. See [block hashes](blocks.csv), [signed responses](measurements.csv), [all translations](translations.csv), [insertion tests](sensitivity.csv), [maxima over twelve scores](family.csv) and [exploratory profile fits](diagnostics.csv). Credits to [Ma and collaborators](https://seti.berkeley.edu/ml_gbt/MLSETI_NatAstron_arxiv3.pdf), [Breakthrough Listen](https://seti.berkeley.edu/opendata/) and the Green Bank Telescope.
