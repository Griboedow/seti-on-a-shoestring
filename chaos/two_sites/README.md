# Can two telescopes use the same flash as a reference?

**The brightest peak supplied timing, but the finer structure did not supply a common sequence at 64 µs cadence.** In an overlapping passband, Nançay selected 67 strong changes and Westerbork selected two. Only one of the two shared selections had the same sign. The instruments agreed on 125 of 233 signs without a strength cutoff.

![Aligned burst profiles, scatter of measured curvature at two sites, and the effect of gain on sign recovery and shared selections](reference.png)

[Hewitt et al.](https://arxiv.org/abs/2308.12118) observed the same burst B2 of FRB 20220912A from France and the Netherlands. A common irregular light source could let receivers obtain shared values without a local replica of the source. [Dawson et al.](https://arxiv.org/abs/2201.05763) explored pulsar fluxes for this purpose. Our [protocol](protocol.md) gives the latter paper's second author first in error. Here we use fine structure *within* a single burst. The two released products share total intensity. Neither polarization angle nor electric-field phase can be checked between these files. Agreement alone would not demonstrate deterministic chaos, secrecy, or an intentional message.

## Registration and corrected frequency order

We matched the brightest sliding 16 µs average at Westerbork to the brightest Nançay bin and refined the lag over ±32 µs. The [fitted peak correlation](corrected_registration.csv) was 0.985 over 33 bins. Its lag of 65.899 ms includes different file origins. We excluded all groups within 32 bins of that peak from scoring. The clocks were aligned retrospectively.

The [first comparison](scores.csv) used the descending frequency vector declared in the authors' Figure 9 notebook and gave a peak correlation of 0.393. The final plot in that notebook reverses the vector. To resolve the discrepancy, we compared two formats of **Nançay alone** using 3,000 bins of receiver noise away from the burst. All 93 usable calibrated channels matched their strongest raw counterpart in the reverse order. The [median correlation](orientation.csv) was 0.901 versus −0.003 at the same offset. The calibrated file increases from 1230 to 1738 MHz, while the filterbank decreases. We repeated the fixed calculation changing only that mapping. The [axis check](orientation.md) was prompted by the first result. Both analyses use the same sky event.

## What survives without an exchanged list?

Use four 16 µs intensities in order. The outer two minus the inner two cancel a linear trend. Each station separately compares that difference with five times its off-burst scatter. A common list requires both the same slots and the same signs.

| Nançay band versus Wb | Every slot | Strong at Nançay | Strong at Wb | Strong at both |
|---|---:|---:|---:|---:|
| 1240–1332 MHz | 125/233 | 35/67 | 1/2 | 1/2 |
| 1400–1700 MHz | 130/233 | 26/41 | 2/2 | 1/1 |

Numbers count equal signs over comparisons. The comparison band at Westerbork always stays at 1240–1332 MHz. None met the [criteria](implementation.md). The endpoint difference, which retains slopes, gave 63/93 in slots selected by Nançay in the overlapping band, highest among all circular shifts but below 80%. It is a secondary diagnostic. [All controls](corrected_scores.csv) · [Local selections](corrected_masks.csv)

In the overlapping band one would need about 198 bits to list 67 positions chosen from 233 using a uniform fixed-size codebook, even if the count is known. This is a cost illustration, without assuming the observed selections are random. With a fixed clock, random filler for locally rejected slots and erasures chosen at the other end, the expected received error rate is 50% in both directions. Sending plain bits over the assumed perfect delivery path would be simpler.

## Does better sensitivity solve it?

The [simulation](replay.md) gives the second receiver the exact Nançay shape in ten separate off-burst backgrounds, including a copy of the first receiver's noise. The fitted peak gives a local signal-to-noise ratio at Westerbork of 0.061 times Nançay's. This ratio need not hold elsewhere. At that scale the copy gave 495/670 correct signs at Nançay-selected positions. The real sample performed worse. Unequal sensitivities explain why a shared list is difficult but do not reproduce the entire observation.

* Doubling the fitted gain gave 579/670 correct signs and 10/10 passes with known positions. The median overlap of independently selected lists was just 6%.
* At 16 times the gain the median overlap reached 89%. At 32 times it fell to 65% because more extra slots crossed the threshold. Matching the two receivers' nominal sensitivity gave 90%. The factors scale the copied waveform, with fixed noise and known registration. They cannot be translated directly into telescope sizes.

**A failed control matters here.** The original joint shift test was inconclusive even for an exact copy. Only four of 249 shifts retained enough jointly selected positions for the required 100 controls. We kept that result and [checked a second statistic](replay_audit.md) counting one-sided choices as well. This diagnostic accepted the perfect copy, 10/10 at 16 times the gain and 0/10 at the measured scale. No conclusion relies on a failed sensitivity control. [Replays](replays.csv) · [Secondary checks](joint.csv)

## Reproduction

Run `python verify.py` offline to recompute both registrations, all sign counts, displaced controls, receiver-noise direction checks and simulated copies. Run `python ../source_phase/retrieve.py`, `python retrieve.py` and `python verify.py --raw` to audit the [original files](survey.md) including both archive digests. Run `python figure.py` for the plot. The Westerbork member was first read from complete early ranges, then matched byte for byte to the verified archive.

The local locks have no independent timestamp. The verifier checks the [original plan](plan.json) and a [loader fix](import_fix.json) that restores the module path before importing the Westerbork downloader. The first noise audit tried a filterbank normalization range extending past the available non-wrapped data. It stopped before computing any channel comparisons. The [working audit](axis_lock.json) uses [7500,9500) after the 90 ms crop for that normalization. [Raw profile counts and frequencies](channels.json) and [corrected Nançay frequencies](corrected_channels.json) preserve the distinction.

Derived from D. M. Hewitt et al., [Dense forests of microshots in bursts from FRB 20220912A, reproduction package](https://doi.org/10.5281/zenodo.10552561), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include channel selection, intensity normalization, filtering, lag fitting, background correlations and simulated signal copies.
