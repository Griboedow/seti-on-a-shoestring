# A weak line predicted in ten other directions

**All ten forecasts passed.** The line near 1,689.100 MHz in the direction of HIP 53350 is a weak copy of a much stronger signal one coarse spectral channel away. The telescope recorded the same relationship toward stars 22° to 95° away in ten other observing runs. We reject the apparent association with HIP 53350. These measurements do not identify the transmitter.

![The same curved track in two frequency bands and the measured power ratios on ten independent pointings](copies.png)

## Why it looked interesting

HIP 53350 was a comparison star. Its first [selected hit](../returns/predictions.csv) has the expected drift for a stable distant clock within 0.004 Hz/s. It had no previous hit toward another star within 5 kHz in this survey. The [pixel test](../returns/checks.csv) found positive power on 15 of 16 rows and the strongest contrast among 2,551 placements. A week later there was no convincing return at the predicted sky frequency.

In that same first scan a much stronger line shared the catalogue drift of −0.095665 Hz/s, 2,929,687 Hz higher to catalogue precision. This is the [coarse-channel spacing of the Green Bank system](https://arxiv.org/abs/1906.07391) to within rounding. The [hit table](neighbours.csv) contains upper-band detections within 5 kHz toward 83 distinct named fields. Only two fields have a corresponding lower-band hit in that window. The absence of a catalogue entry offers little protection against a weak copy.

## What the spectral images showed

We [fixed the offset and score](https://github.com/Griboedow/seti-on-a-shoestring/blob/e4d7932/offset/plan.md) before extracting the upper band. The two peaks matched exactly in 15 time rows and to within one native channel in the remaining row. The line brightened as its frequency began falling more rapidly. The three-channel power correlation was **0.99920**. Even the residual shapes of the three pixels after subtracting their row means correlated at **0.99852**. The exact offset outscored all 2,550 translated tracks in the weaker half of the scan.

We measured a slope of 0.080218 in fractional excess power, dividing by each band's per-row median. This is an empirical ratio in these processed spectra. It is not a calibrated ratio of incident flux densities.

[Pixel matches](mapping.csv) · [First result](result.csv) · [Translations](control.csv) · [All nearby maxima](maxima.csv)

On the preceding and following visits to HIP 54426, 3.12° away, the upper line approaches and recedes from the same frequency region. Its peak moves from about −183 to −57 Hz relative to the upper origin on the first visit. During the HIP 53350 visit it moves from −7 to −27 Hz. The next visit covers −60 to −250 Hz. The gaps leave the exact intervening trajectory unknown. In the lower band neither flanking observation had a peak above seven robust scales inside ±1 kHz. Stacking along the upper tracks revealed ratios of **8.018% and 8.053%**, with ranks 1 and 15 out of 2,551. We had already inspected both sets of maxima. At the next date none of the three fixed-receiver tests passed the specified rule.

## Predictions on other stars

We then [fixed ten other pointings and a power prediction](https://github.com/Griboedow/seti-on-a-shoestring/blob/3f9e85f/offset/transfer_plan.md) before extracting either raw band from those scans. These were the strongest qualifying upper detections, one per observing run and star. There was no selection on measured lower-band power. Each time row uses the upper maximum in a 2 kHz window and exactly the same three native channels one coarse step down. There is no lower-band frequency adjustment.

The test required positive sums in both halves, a ratio within a factor of two of 8.02%, and a top 1% score against translations. We predicted at least four of ten passes. **All ten predictions ranked first** among the 2,551 placements per scan. The ratios ranged from 7.16% to 8.19%, with a median of 7.91%. Both fine-channel spacings in this archive, about 2.794 and 2.836 Hz, gave the same result.

[Forecast list](predictions.csv) · [Results](test.csv) · [Per-row tracks](tracks.csv) · [Control ratios](translations.csv.gz)

The two spectra share a broad response shape and some short-range noise. Selecting bright upper pixels can therefore also select positive lower pixels. An [exploratory local check](local.csv) divided each 1,024-channel block by its median and subtracted symmetric three-pixel flanks nine channels away. Off the chosen line, local pixel correlations in the ten scans were 0.057–0.072. All ten transfers still ranked first. In a later weak observation with an erratic upper track the same local check gave a high rank even though the row powers were uncorrelated. A rank alone can mislead. The quantitative case rests on the original shape match, the change in telescope direction and the reproducible ratio when a strong line is present.

A recurring interferer with a copy produced during channelization is a natural explanation. A spectrometer can also make a copy of a celestial signal. The transfer across distant directions is important evidence against a source unique to the original star. Nothing here requires two independent emitters or a specific satellite.

## Reproduce

Run the [two-date search](../returns/findings.md) first to populate the local cutouts. Then run `python catalog.py`, `python adjacent.py`, `python verify.py`, `python sample.py`, `python retrieve.py`, `python transfer.py`, `python local.py` and `python plot.py` from this folder. [Original cutout hashes](blocks.csv) and [additional file identifiers and hashes](transfers.csv) describe the public Green Bank HDF5 products and the extracted arrays. The [archive](https://seti.berkeley.edu/opendata/) provides processed power spectra. Voltage data are outside this test.
