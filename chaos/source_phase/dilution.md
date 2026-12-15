# A controlled peak on top of uncontrolled emission

The [full-peak experiment](protocol.md) recovered all 64 map placements at 12°. The polarimetric data are very precise when the entire 48 µs window is rotated. But many selected peaks ride on a bright broad component. [Hewitt et al.](https://arxiv.org/abs/2308.12118) discuss differing spectrotemporal behavior of the narrow and broad emission. Several incoherent polarization components can contribute to one Stokes measurement, as in [pulsar mode models](https://arxiv.org/abs/1012.5434). The short peak may account for only a fraction of the field's observed Stokes vector. This is a new sensitivity test on measured backgrounds, planned after the sky scores. No new sky candidate decision will be made.

## Fractional model

Use the same 139 narrow peaks in B1 and B2. Let f be the fraction of the integrated Stokes vector subject to a rotation δ on a given peak. For two signals with identical initial fractional polarization adding incoherently, the linear polarization is multiplied by

$$
(1-f) + f\exp(2i\delta).
$$

This preserves I and V. Its magnitude is at most one. For small rotations, the observed angle is approximately fδ. This model assumes common f across frequencies and common polarization before the change. It is an illustration of blending. The unknown physical components cannot be separated uniquely and receiver noise should not physically rotate with a signal.

* Use uniform fractions 1, 1/2, 1/4, 1/10 and a fraction estimated from I alone for each event. Use summed normalized I in the three peak bins. For the background, average the three closest permitted reference bins on each side within the original reference interval. Interpolate the two means to the peak center using their mean bin positions. If fewer than three bins remain on either side, use the median of the full reference. Clip the estimated excess over three times this background to [0, peak total], divide by the peak total. Report f, including zeros. Test every event in its original slot.
* Replay the same generators and starts at intrinsic scale 12°. First use the existing reader assuming the full signal rotates. Also report an informed receiver that assumes it knows f exactly and divides the measured angle by f, with a floor of 0.1, before the original clipping rule. Apply the same adjustment to the blank. This small-angle approximation uses no injected signs. It amplifies angle errors too. Check the original sensitivity requirement on each variant, including false positives on the one-step mimic. Neither a fractional-model gain nor its failure can prove which fraction the source can change.

## Interpretation of the low agreement in B2

On B2 the measured sets agreed on only 17 of 54 signs. This was the opposite direction to the forecast. As a post hoc robustness diagnostic, report both exact agreement tails for the original split. Compare the agreement with a split by unmasked hardware channel parity, two contiguous halves, and 999 random balanced partitions of the surviving channels. The same partition applies to every peak of one burst. Report the middle 95% of agreement counts and the fraction at or below the original count. This describes partition dependence. It is not a significance test for an opposite-sign transmission. Do not select or refit a new sky rule from it.
