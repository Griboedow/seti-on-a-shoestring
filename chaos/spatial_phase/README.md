# Which directions reveal a radio link using a chaotic reflector?

**The signal carried ordinary eight-phase symbols. Switching the reflector left few bit errors at the intended position and many at other positions. A single-channel phase test even missed one of the intended receivers.** The [companion model](../spatial_control/README.md) shows that the spatial contrast under study can arise from other switching rules.

[Xu et al. (2025)](https://doi.org/10.1038/s41467-025-60725-1) measured an indoor link near 2.47 GHz. Part of a programmable surface focused the reflection and other elements changed with a digitally generated sequence. The experiment demonstrates a reason to vary the reflecting paths when a direct path is weak and the desired receiver occupies a narrow region. We tested which features survive with the symbol times supplied and the command withheld. The paper already showed the constellations and overall error rates.

![Measured bit errors across five offset angles and retention of eightfold phase structure across three angles in each of two indoor layouts](directions.png)

## What a single recording revealed

We counted [60,000 reported bit error indicators](errors.csv). All ten fixed-focus columns had zero errors. With switching, the two intended positions had 0/3,000 and 85/3,000 errors. The eight other columns ranged from 514 to 1,408 errors in 3,000 bits. Two physical layouts and five tested directions do not define an angular beamwidth. Even 47% errors on one bit reader cannot establish secrecy.

We examined [12,000 measured complex symbols](measured.csv) for regular angular spacing. For candidate orders 1 through 16 we multiplied the received angle by that order and averaged its unit phasor. The first 400 symbols selected the order with the largest resultant. Each subsequent group of 200 had to prefer the same order and project at least 0.30 along the original axis. We never supplied the number eight to the selector. We knew the true order when designing the experiment. See the [original protocol](protocol.md).

| Recording | Records with stable order eight | Weakest later order-eight projections |
|---|---:|---|
| Fixed focus at 0° | 2/2 | 0.996, 0.999 |
| Fixed focus at +20° and +40° | 4/4 | 0.744–0.955 |
| Switching at 0° | 1/2 | 0.827, **0.159** |
| Switching at +20° and +40° | 0/4 | −0.068 to +0.003 |

All four off-axis losses were predicted. The on-axis requirement failed in layout 2 despite **97.17% correct bits** and order eight winning every group. No independent continuous rotation passed in 576 trials. Cycling regularly through eight angles passed every time. Shuffling symbol order still gave 336/576 passes. A regular alphabet establishes neither the presence nor the absence of chaos.

## Why a readable signal can disappear

A receiver knowing the sector boundaries can read every phase within 22.5° of its intended value. A phase error between 11.25° and 22.5° contributes **negatively** to the eighth angular moment, even when the symbol is correct. With equally likely sectors and independent uniform errors spanning each sector, the resulting phase distribution is exactly uniform on the circle. An ideal reader still recovers all three bits per symbol almost surely. The example assumes exact timing, known angular origin and no additional noise. A finite check in [reference.py](reference.py) verifies the first sixteen moments and all 1,000 decisions.

The demo software's simulated transmit sequence did [not match the measured tracks](alignment.csv) under the two tested conventions and 9,001 offsets. Instead we took the first fixed-focus recording as a tentative reference, snapped its phases to eight sectors and tested it against the other recordings, row for row. [All eleven](paired.csv) had stronger later agreement than any of 599 nonzero circular shifts. Their measured commands appear to be repeated. This is a retrospective check across records, with no evidence of simultaneity.

For the missed receiver the [weakest group](components.csv) had 118 symbols in the inner region, 67 in the outer half of the same sector and 15 beyond, measured against this reference and the initial mean phase. Contributions to the original score were +0.407, −0.202 and −0.046. That sector origin differs from the experimental reader's. In the 600 later symbols the mean-product receiver disagreed with the reported symbol-error status 30 times here and up to 417 times elsewhere.

## Do the phase records and reported errors agree?

This [second follow-up](labels.md) used the first 400 **labeled** symbols per track for calibration. A constant angle on each recording had to reproduce which training triples contained an error. We then selected one common labeling of the eight sectors from 5,040 distinct assignments, after accounting for a common XOR. The best labeling differed by one bit between every pair of neighbors. It was unique under that normalization and missed two training flags.

On the six mixed records that calibration [predicted 10,799 of 10,800 later bit error flags](consistency.csv), including the exact affected bit within a symbol. The five further fixed-focus tracks had no discrepancies or errors. Five mixed records had nonconstant later error masks, and in each case none of 599 cyclic shifts matched as closely. The sixth mixed record had no errors. The flags describe disagreements between the published transmitter and receiver. **This result measures the consistency of two products from the same experiment.** It assumes a clean version of the same command and known earlier error labels. A telescope observing an unknown signal normally has neither.

## Reproduction and limits

Run `python verify.py` for the offline arithmetic, [phase projections](orders.csv), independent synthetic alignments, [controls](controls.csv), label solver and hash checks. Run `python figure.py` for the plot. For a full audit use `python retrieve.py` with requests, then `python verify.py --raw` with NumPy, pandas and openpyxl. The replay reads the workbook without editing it and never executes the authors' programs. The [first plan](plan.json), [reference comparison](pair_plan.json) and [label fit](label_plan.json) are locally hashed in sequence. We had seen [the earlier summaries](reference.md) when selecting the additional tests.

Source materials are the [workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-60725-1/MediaObjects/41467_2025_60725_MOESM5_ESM.xlsx) and [software archive](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-60725-1/MediaObjects/41467_2025_60725_MOESM3_ESM.zip) of Jia Wen Xu et al., *Chaotic information metasurface for direct physical-layer secure communication*, Nature Communications 16, 5853 (2025). Only new summary statistics and analysis code are included here. The original workbook, command arrays and symbol traces stay in the local cache.
