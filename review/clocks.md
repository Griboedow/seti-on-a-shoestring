# Clocks, alignments and the irregular dips of HD 139139

[Results](../RESULTS.md#timing-transits-and-multiple-planets) · [Offline checks](check_clocks.py)

**Keep HD 139139 on the observing list.** The dips are visible in K2 counts, but their origin remains uncertain. No timing pattern in this review supplies convincing evidence of intentional signalling.

## HD 139139 needs a second detector

* **What K2 saw.** Across the 28 published event windows, [raw and calibrated images](../smear/findings.md) recover 90% and 88% of the nominal depth in aggregate. The event times came from these images. Readout rows recovered just 19 of 256 injected copies at nominal depth with masks refitted. A miss there carries little weight.
* **Why the detector matters.** On matched exposures the depth scale fell from 0.881 to 0.090 when the [brightest column was withheld](../halo/findings.md). Only 22 of 4,308 placements gave as large a discrepancy, including the selected placement. A column failure can mimic this. Across four eligible [confirmed transits](../halo_control/findings.md) the reconstruction retained 47–118% of direct depth. That small sample cannot establish a false alarm rate.
* **What Gaia missed.** The closest of 153 [visits to the two stars](../gaiapair/geometry.csv) was 17.75 hours outside a dip. All three other dimmings on B occurred at small projected separations along the scan. Scatter and reported errors both increased at that geometry in [30 of 30 eligible comparisons](../scanpairs/findings.md). Gaia cannot assign the K2 dips to B.
* **What failed.** Only two disjoint pairs fit the [shared orbital plane model](../randomclock/findings.md). Reshuffling produced at least two in 49,115 of 49,999 trials. The useful next evidence would be a simultaneous dip on independent detectors, ideally resolving A and B. One-time crossings remain possible.

## Apparent predictions that failed

| Lead | Decisive observation or control |
|---|---|
| [Kepler-27 d → c](../nodes/test/findings.md) | The late score beat 9,999 shifts, but there were only 10 and 11 episodes against 12 required per half. Early contrast was negative. A [linear baseline](../aperture/findings.md) reduced the late image contrast from +646 to +21 ppm. [Kepler-261](../common/findings.md) acquired a similar excess from the mask alone. |
| [Kepler-334 b → c](../nodes/test/findings.md#kepler-334) | The only adequately covered orbital forecast of four had a late rank of 0.0473 against 0.00357 required. Subtracting negative controls supplied most of the excess. |
| [Kepler-524 and Kepler-100](../passage/findings.md) | Kepler-524's quarter 14 departure score averaged +1.116 on 14 complete trips and −0.935 on eight other trips whose arrivals were missing. Kepler-100 led for paired brightening but had zero trips with both scores above +1. |
| [Kepler-1312 b](../timing/findings.md) | The catalog's late delay of 14.21 min became 0.305 and 0.023 min in the two [flux reductions](../timing/rechecked.csv). Both use the same exposures. |
| [Shared transit depths](../transits/findings.md) | The weakest of six Kepler-718 b / Kepler-961 b correlations fell from 0.872 to 0.122 or 0.150 after remeasurement. TESS lacked sensitivity. The Kepler-543 b / Kepler-435 b correlation changed sign. The [Kepler-718 flash test](../dropped/extended.md) asked a different question. |
| [TRAPPIST-1 d behind c](../alignments/findings.md) | A mean excess of 4,571 ppm in 12 windows fell to 186 ppm in six later windows. Other spikes showed a flare or detector-wide changes. |
| [HD 61518](../chaos/joint_optical/README.md#six-further-visits) | The [two apparent codes](timing.md#did-two-analyses-independently-find-a-code) used the same sectors. A constant six-bit word automatically has even parity. In six further visits, 537 of 705 words were constant. Four visits also passed parity at unrelated durations. |
| [Gamma-ray burst response](../sync/findings.md#why-the-best-looking-events-failed) | Six strong coincidences in 625 visits matched a shuffled mean of 6.66. Only 37 of 48 follow-ups covered the window. None gave a strong repeat. Motion fits HD 97584, G 253-6 looks flare-like, and TIC 367856400 lacked a useful repeat check. [Two-star flashes](../arrivals/findings.md) also failed, with only six complete ZTF pairs. |
| [NICER delays](../pilots/findings.md) | HR 1099, Sigma Gem and UX Ari repeated their bins. All three delays also passed in background fields and other stars. |
| [W3(OH)](../chaos/clock_phase/README.md) | The apparent 22.37 ms clock was the longest allowed. It won 772 of 798 fits even after shifting one line. Four follow-up stretches failed. [W75N](../chaos/maser_bridge/README.md) also failed its separate test. |
| [FRB 20220912A](../chaos/repeat_sky/README.md) | All three bursts passed at 336 µs. Their best lags differed and 113, 61 and 113 of 113 delays met the correlation cut. No folded pattern transferred. Smooth changes passed the initial search 24/24 times without selecting 336 µs. [Two-site intensity](../chaos/two_sites/README.md) agreed on 125 of 233 signs away from the peak. |
| [FRB 121102](../chaos/repeat_frb/README.md) | No fluence or clock prediction transferred at FAST. The 163.84 µs field delay failed in all four other Green Bank bursts. A separate [polarization test](../chaos/polarization_clock/README.md) lacked enough symbols at the selected duration. |

## Physical signals and receiver limits

[PSR B0834+06](../chaos/scintillation/README.md) predicted one fringe to 0.5° before the contrast weakened. [B1937+21](../chaos/parallel_reference/README.md) matched 72 of 94 pulse pairs to their scattered tails, consistent with ordinary propagation. [J0953+0755](../chaos/longitude_clock/README.md) supplied a [common pulse count](../chaos/parkes_count/README.md) without a repeating word. The [B1641−45 OH line](../chaos/stimulated_oh/README.md) had seven positive date estimates, but neither pool cleared its threshold. [Vela X-1](../chaos/accretion/README.md) recovered its known orbit.

[Beta Pictoris](../chaos/gate_stars/README.md), [CY Aqr](../chaos/optical_pump/README.md) and [Vela](../chaos/pulsar_dilution/README.md) supported strong **simulated** signals. [MV Lyrae](../chaos/arrival_gate/README.md) lacked a stable 720 s phase, and tiny period offsets defeated even simulated clocks. FRB 20221022A yielded a [previously reported polarization swing](../chaos/swing_track/README.md) in the same burst. Its [clock test](../chaos/sector_track/README.md) lacked adequate exposure at the primary resolution. Hardware, laboratory and spacecraft benchmarks measure receiver behavior only.

Run `python review/check_clocks.py` from the repository root to recount selected diagnostics from the archived tables. This review reuses the original observations and controls. It adds no new sky trials.
