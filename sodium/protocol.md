# Would a similar M5 star repeat the infrared rise?

In a [first comparison](../edge/findings.md), two individual seasons rose more than LHS 1817. Neither repeated. The 13 stars with K spectra had weaker sodium and CO features. The [white dwarf](../photocentre/findings.md) changes the binary's optical colour. Select new stars by **spectroscopy** and require persistence in **two releases**.

[Newton et al.](https://arxiv.org/abs/1310.1087) measured M dwarf sodium. [SPHEREx libraries](https://doi.org/10.3847/1538-4357/ae8aed) study cool atmospheres. We found no published test predicting recurrent 4.8 μm rises from the closest M5 analogues of LHS 1817.

1. Start with the [80 M5 standards](../absorption/findings.md) with known K spectra. Require a unique nearby-star match, Ks ≥7.5 and no use in earlier SPHEREx fits. Rank by squared distance to LHS 1817 in sodium equivalent width and CO coefficient, in units of 1 Å and 0.1. Take the nearest 32 with ≥12 D6 frames in each release. Sample at most 22 frames per star per release evenly in time.
2. Use the [same 20-star reference and measurement](../edge/protocol.md) separately in DR1 and QR3. The primary count is stars with a rise ≥3.54% in DR1 **and** ≥4.02% in QR3, using unrounded target values. Also compare the minimum rise in the two releases. Report the nearest match, coverage losses and release-to-release scatter.
3. Inject the measured fractional rise above 4.80 μm into every usable image flux. Quantify recovery under the original sampling. A low recovery rate would limit any inference from zero matches. The target spectra are known.
