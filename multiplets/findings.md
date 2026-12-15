# Can an unknown clock be recognized from the motion of two carriers?

**We recovered a stable clock signature, but it followed the telescope through unrelated pointings.** No primary field is a convincing candidate for a localized transmitter. The strongest reason to downgrade HIP 4845 is a further prediction about other frequencies that worked even during the comparison scans.

## Method and results

The [design](protocol.md) was committed before this search. The [Breakthrough Listen 2017 data](https://seti.berkeley.edu/lband2017/downloads.html) and [original paper](https://arxiv.org/abs/1709.03491) describe a drift search on individual signals. We use simultaneous line pairs. The ratio of their frequencies and their relative slopes should be almost invariant to unknown bulk velocity or acceleration. This reaches systems without a measured radial velocity. It also makes an excellent detector of interference.

There were 752 complete three-visit sequences toward 661 distinct primary targets, each with a comparable set of three interleaved reference scans. A line was tested against the opposite pointing class in the same run within 1,900 s. At least two such scans were required. Limits in the protocol refer to the uncorrected tabulated frequencies. The 25 Hz prediction tolerance applies to the low line. The ratio test constrains the second line. Visits 1 and 3 were also compared directly.

| Quantity | Primary | Reference |
|---|---:|---:|
| Scans | 2,256 | 2,256 |
| Isolated qualifying lines | 123,844 | 111,857 |
| Within-scan compatible pairs | 4,799,109 | 5,026,299 |
| Pair matches across any two visits | 46,134 | 815,124 |
| Target and run combinations with at least one match | 97 | 91 |
| Same count with propagation reversed | 16 | 12 |
| Exact two-line chains through all three visits | 139 | 124,307 |
| Target and run combinations with such a chain | 14 | 12 |

Repeated matches share rows and dense spectral regions. Many pairs can come from the same clock. A reference group uses the label of the corresponding primary target, even though its three pointings may have different sky coordinates. In 18 groups both classes had pairs. The 79 primary-only and 73 reference-only groups give a descriptive one-sided sign test p of 0.343. The groups are not independent trials of equal sensitivity. The counts give little reason to infer a population excess. Reversing propagation is a control for the time ordering of the frequency changes. A real terrestrial oscillator also passes the forward test preferentially.

We injected two artificial lines before the hit-level cuts in the first two primary visits of each sequence. They had S/N 35, constant fractional drift across frequencies with the low line drifting at 0.035–1.3 Hz/s in either direction, and simulated rounding. The original comparison data were retained. Of 752 injections, 698 survived and zero survived with the wrong propagation sign. The result is conditional on both lines having been detected by the original pipeline. Injections were above 1.352 GHz and test two visits only.

## The unusually clean pair at HIP 4845

Of 139 three-visit pairs, 138 had at least one first-visit frequency within 600 Hz of a line in the full reference archive. All 139 had a neighbor in at least one of the two 5 kHz intervals. This is diagnostic information. It does not show that the neighbors caused the signals.

The remaining pair began at 1,371,980,548 and 1,724,975,544 Hz. In the first scan the lower frequency divided by 1,372 gives 999,985.822157 Hz. Multiplying that tick frequency by 1,725 predicts the upper line to 0.78 Hz. Repeating the calculation independently in the next two primary visits gives errors of 3.66 and 0.25 Hz. The integers were selected after seeing the pair.

A stronger test uses frequencies and directions outside the selected pair. Interpolate the inferred clock quadratically in elapsed time from the three observations of the lower line. In each scan count distinct harmonics from 1,100 through 1,900 within 10 Hz of prediction, using the full hit list. The primary scans contain 23, 26 and 26 such harmonics. The three interleaved comparison scans toward HIP 4044, HIP 4137 and HIP 4276 contain **12, 13 and 11**. Frequencies at 1,125, 1,225, 1,375 and 1,400 times the tick are examples shared across directions. The three scans did not need to contain the original pair for this test to work.

Across the entire archive, excluding the three selected primary scans, we also estimated the tick independently in each pointing from nonzero-drift hits within 80 kHz of 1,372 MHz. The upper harmonic was present within 10 Hz in 44 other scans, split equally between primary and reference. The detailed clock family thus offers a plausible explanation even when a conventional veto on the two individual carriers is silent. Its physical source remains unidentified. The ±80 kHz range, integer grid and quadratically varying clock are exploratory follow-ups. No probability of extraterrestrial origin is assigned.

## Reproduction

Rebuild the reduced hit blocks and scan index as in the [common-carrier study](../network/findings.md). From this directory run `python search.py`, `python audit.py` and `python clock.py`. The large intermediate matches file is regenerated locally. The [selection totals](summary.json), [field counts](groups.csv), [three-visit pairs](primary_triplets.csv), [injections](injections.csv), [time-dependent clock](comb.csv) and [other clock detections](comb_other.csv) are retained here. The data are credited to the Breakthrough Listen collaboration under the terms on the linked download page.
