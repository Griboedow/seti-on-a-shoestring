# Can we predict a line too faint for the catalogue?

The [first test](plan.md) [worked](result.csv). The two peaks coincide to the native channel in 15 of 16 time bins, always within one. Their three-channel powers correlate at 0.99920. Removing the mean in each three-pixel group still gives a correlation of 0.99852. The fitted slope of weak on strong through zero is **0.08021838** in fractional excess power.

## Nearby pointings already open

Looking ±1 kHz from the upper frequency, both immediately adjacent HIP 54426 observations have strong tracks. The same windows in the lower band contain no peaks above seven robust scales. We have already examined both sets of maxima, the previous sky test and the underlying spectra. We have not stacked along the upper line's measured trajectory in the two lower spectra. Predict that both immediate neighbors contain the same fractional copy. Report all five other observations, including the later date where upper lines are weak or absent. These are exploratory checks.

## Ten more directions before opening their two raw bands

Use the [catalogue](neighbours.csv) to [select](sample.py) the ten strongest upper-band hits within 5 kHz of 1,692,029,900.5 Hz, excluding the previous [48 observations' source names](../returns/archive.csv) and two days on either side of the HIP 53350 observation. Keep one per star and observing run, preferring higher signal-to-noise and then earlier table rows. The [ten predictions](predictions.csv) fix the scans and frequencies. Include failures and missing spectra without replacement.

1. For the first 16 integrations of each scan, divide each band by its own per-row median over 65,536 native channels and subtract one. Take the peak in each upper row within 1 kHz of the catalogue frequency. No adjustment of the measured peak is allowed. Look exactly 2,929,687.5 Hz lower in the same row. The original six observations retain their common frequency origin from the first test.
2. Sum each three-pixel group centered at these positions. Let S and W be the 16 upper and lower sums. Estimate the ratio by (S·W)/(S·S). At the lower band also compute this ratio 2,550 times with the exact same upper template, translated by ±1 to ±1,275 steps of 24 native channels. Report the upper rank including the true prediction, ties against it. Also report total unweighted lower power and its two half sums.
3. For each scan predict a positive unweighted sum in each half, ratio rank ≤0.01 and amplitude within a factor of two of 0.08021838. Predict this joint result on at least four of the ten distinct runs. We report all ten outcomes. The comparison translations are correlated, and a wide range of frequencies can contain other emission. These are empirical ranks, without a claim of independent trials.

A consistent lower copy across widely separated directions and dates would support a shared instrumental response to a recurring line. This experiment cannot distinguish every stage of the receiver chain or independently establish where the stronger line originates.
