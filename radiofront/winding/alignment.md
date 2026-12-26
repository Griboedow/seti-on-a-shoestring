# Correct the channel clock before testing transfer

The [initial run](TPA.csv) searched the arrays as stored. It found three single-channel fits in J0624−0424 and J1645−0317. Neither had simultaneous two-channel training exposure. Only 46 stars had any usable window in two channels per half. [Synthetic recovery](TPA_catalogs.csv) was 1,884/2,944 at the inserted slot for an ideal turn. This test assumes a common **arrival** bin, which is inappropriate for a signal traveling through interstellar plasma.

The channel intensity peaks in several example stars are far apart. The final HISTORY records inspected for J0034−0721, Vela and J1645−0317 show DEDISP = 0. For example, the eight Vela intensity maxima occupy bins 294, 679, 208, 848, 547, 309, 117 and 976. A preliminary header calculation using F0 reduced this to an 11-bin range. No transfer or alignment of polarization has yet been evaluated. These are the same observations and individual fits already seen, so label the corrected transfer a follow-up.

**Apply only the predicted cold-plasma delay.** Use the [same coefficient as the earlier Vela reduction](../../chaos/pulsar_swing/verify.py). For a channel at DAT_FREQ ν in MHz, circularly advance all four Stokes parameters together by the nearest integer to

    4148.808 × DM × (1/ν² − 1/OBSFREQ²) / TBIN

Use DM from SUBINT, OBSFREQ from the primary header and the actual final resolution in seconds from HISTORY TBIN. Require those headers for uncorrected files, leave already corrected data alone and report missing values. Report the median pairwise correlation of subband total intensity before and after registration. Do not select or adjust shifts by it. A constant rotation of Q,U per channel was already allowed. Use exactly the [original](plan.md) thresholds, selection, sample, full scan and controls. Integer shifts must preserve all single-channel counts. The Lovell comparison needs no alignment.

A transfer requires a training pair and a match in two more subbands. Report every single-channel fit with its other-channel coverage and residuals. Retain the original results separately. Neither run supplies independent evidence for a candidate seen in the other.
