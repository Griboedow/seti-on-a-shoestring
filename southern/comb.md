# Two Parkes events point to a much wider pattern

**We found strong lines at 17 of 128 predicted frequencies outside the initial slice of the Fomalhaut recording. Combining those 17 frequencies reveals a peak in all three reference scans, including two in which no single new tooth reached our diagnostic threshold.** The source is most plausibly interference. This is a useful positive control for finding structure hidden below the threshold of a line catalog.

![Frequency extrapolation and the stacked response in six alternating pointings](comb.png)

## Where this came from

[Price et al., Figure 9a](https://seti.berkeley.edu/listen2019/BL1327stars.pdf#page=19) showed the Parkes event near 3,427.507728 MHz. They already identified interference in the [10 cm sample](https://seti.berkeley.edu/listen2019/BL1327stars.pdf#page=16) and discussed the Australian National Broadband Network. We cannot identify a specific service from our measurements.

The [released event list](https://seti.berkeley.edu/listen2019/pks10cm2019_events.csv) contains two hits toward HIP 113368 in scan p48. We used them to check the [native frequency scale](convention.csv) for a [different test](protocol.md). With positive channel spacing and the published negative drifts, the maxima in a small search around each frequency fall 0.07 and 0.39 Hz from the predictions. A native channel is 2.794 Hz wide. The opposite drift is much less effective. The two events, at 3,427.448666 and 3,427.507728 MHz, strengthen together. Four other peaks in the same 126 kHz slice suggested a common spacing.

The [prediction](https://github.com/Griboedow/seti-on-a-shoestring/blob/05c8c71/southern/comb_plan.md) preceded examination of the wider spectrum. A linear fit to [63 usable row peaks](training_teeth.csv) from six lines gives a spacing of 9,842.818 Hz, drift of −0.04169 Hz/s and RMS residual of 1.90 Hz. The two catalogued events are six steps apart. A steady clock moving with the star gives about −0.27 Hz/s at this time. The direction, timing and assumed motion matter more here than the tiny statistical fit errors.

## What was predictable

We searched 128 extrapolated orders, leaving a gap over the entire fitted slice plus guards. For each line we combined the last four integrations at the predicted drift and took the maximum within seven native channels of the prediction. We compared the mean of these maxima to translations of the whole grid over one spacing. Smaller ranks are stronger. The translations overlap, so the ranks are descriptive.

| Scan | Direction | Rank among 3,523 translations | Rank after dropping five strongest at each shift | Teeth with response ≥8 |
|---|---|---:|---:|---:|
| p48 | Star | 19 | 3 | 17 |
| p49 | Reference | 22 | 6 | 0 |
| p50 | Star | 27 | 10 | 0 |
| p51 | Reference | 26 | 9 | 0 |
| p52 | Star | 22 | 5 | 6 |
| p53 | Reference | 18 | 1 | 2 |

The huge maximum at a different shift in the [untrimmed table](comb.csv) comes from one fixed bin. In all 96 rows the brightest channel in this slice was index 244,842,496, exactly the middle of a 1,048,576-channel block, at 3,428.0390625 MHz. This is the [documented DC artifact](https://arxiv.org/pdf/1906.07391#page=13). Dropping order 60 gives ranks **3, 6, 9, 9, 5 and 1**. The preselected prediction is robust to this control.

As a further diagnostic, we took only the 17 extrapolated orders exceeding a response of eight in p48 and averaged their profiles in the remaining scans. The three reference ranks were **5, 9 and 4**. Panel B normalizes each profile separately for visual comparison. Absolute peaks differ substantially. The result describes the group and does not imply that all 17 lines are individually visible in each scan. At a positive translated frequency the template tests a higher receiver frequency. Adjacent shifts can give nearly identical scores in the ±20 Hz window.

The observations are minutes apart at the same facility and the reference direction is only about half a degree away. These are controls on the original recording, with shared instrument and sky conditions. They do not prove a particular transmitter location. The reference detections and wrong drift make a distant, steady stellar clock unlikely. The narrow-band search at 3.05 and 3.40 GHz remains separate.

## Reproduction

After preparing the [headers and forecast](forecast.py), run `python calibrate.py`, `python comb.py` and `python comb_check.py` in this directory. The programs read native slices from the [Parkes archive](archive.csv). Check [per-tooth scores](teeth.csv), [time rows](comb_rows.csv) and [artifact controls](comb_controls.csv). Each partial read has a power hash. We cannot validate full-object checksums from range reads.
