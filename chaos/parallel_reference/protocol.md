# Frozen pairing and phase forecasts

This local record follows the [acquisition plan](design.md). Only the first 64 giant pulses on MJD 58245 at 327 MHz have been measured. The other prefix ranges may be cached in compressed form. No other signal has been reduced for this test. The pilot showed the onset at about 400–420 µs into the released records, strong coherence within the published detection gate, weaker coherence after it, and no obvious isolated high-delay feature. This guided window choices. Reserve the first 64 records of **both** dates from the test.

## Data

Use 256 records per date at the two separated subband centers 327 and 352 MHz. Match UTC start times across subbands. Treat each circular polarization separately on the sky, but estimate one scattering response per band from both hands, following the [data paper](https://arxiv.org/abs/2305.13274). No coherent addition of different carrier frequencies or unknown pulsar phases. Require chronological order. Within each date reject both records of any consecutive pair separated by less than 4.001 ms, including across block boundaries. Every excerpt is 4 ms long. Excluded records must influence neither templates nor scores.

After the reserved 64 take four successive groups of 48 on each date. The first 24 of each group calibrate that group only. The next 24 are held out. No sample is used in both roles or for another fit. Pulses with noisy estimates still count. Skip a group if fewer than 16 training or 16 test pulses remain. Pair consecutive surviving test pulses within the group for assignment, dropping the last from pairing only if needed. No pulse contributes to two pairs. All adequately recorded test pulses contribute to phase diagnostics.

## Delays and extrapolation

Treat sample 1,250 as the approximate origin, 400 µs after snippet start. Use 500-point windows of duration 160 µs, starting at these relative delays.

| Name | Start in µs | Use |
|---|---:|---|
| prompt | 0 | Measure the unknown complex excitation |
| body | 192 | Positive control inside the discovery span |
| near | 448 | Primary test of a separate part of the scattering tail |
| far_plus, far_minus | 2342 or 2570 | Secondary prediction centered on the measured 2.422 or 2.650 ms feature |
| blank | −352 | Earlier comparison, potentially including ordinary pulsar emission |

Round starts to nearest sample. The far windows are centered at the published epochs' feature positions without a frequency-dependent shift. They each test two conjugate phase conventions, with no free rate. For the other windows assume zero differential rate. For far, rotate the received voltage at each pulse by exp(−2πi f Δt) using f = ±ν dτ/dt. Use ν in MHz and the [Table 1](https://arxiv.org/pdf/2305.13274) delay slopes 4.15 and 4.75 µs per day divided by 86,400. Times are relative to the calibration block mean. Apply the same rule to the training and test rows. Only the time of each tail's acquisition is used for this correction. Assignment sees the corrected projection with no timestamp. A many-path response can change faster than this model allows.

## Receiver comparison

Stack the training prompt windows, one row per pulse and circular hand. Obtain the leading left singular vector u of this complex matrix. The unit-norm matched filter for each window is uᴴ times the corresponding training matrix, normalized to unit length. The arbitrary common phase cancels. A fresh event projects separately onto each frozen filter by conjugate inner product. The output a on the prompt and b on a tail each have four complex entries, two hands by two bands. Their relative sign forecast is positive. Unknown intrinsic field phase, gain and polarization may change from pulse to pulse.

Given two prompt vectors and the two corresponding tail vectors in unknown order, decide in favor of the actual pairing if

```text
Re [(a₁ − a₂)ᴴ (b₁ − b₂)] > 0.
```

This maximizes the sum of in-phase projections. Count exact ties as one half. Compare with the same rule applied to each of three real-valued sets of features.

1. Total fluence per hand and band in the same windows, divided by the square root of the sample count.
2. Weighted intensity, multiplying each raw sample power by the corresponding trained filter's magnitude squared. Normalize those weights to unit Euclidean norm. This intensity receiver benefits from the same training as the field receiver.
3. Magnitudes of the coherent projections. This receiver uses complex voltages within each window, then discards their relative phase.

For the first two subtract a unit baseline before summing. The paired differences cancel a fixed baseline. No model is tuned on validation. Strip the event identifiers from the decision inputs. The ordinary pair ordering in the file is used solely to determine which assignment is correct. The task measures identification conditional on knowing the two possible signals, not acquisition from raw sky noise.

Call the primary field advantage reproducible only with **at least 60%** correct in each epoch and a pooled gain of **at least 10 percentage points** over both intensity receivers. Also require pooled field accuracy of at least 60% on body and below 60% on blank. Report both far signs separately against the same criteria as exploratory checks. Count disagreement wins and losses and give the conditional one-sided fair-coin tail for the observed field total if there are no ties. Pairs in one block share templates and a scattering screen. No astronomical false-alarm probability follows.

## Phase and controls

For individual pulses report Re(aᴴb)>0, phase of the total cross product and normalized coherence. Split strong and weak prompts by mean squared projection ≥ 4, using the prompt alone. Compare early and late halves of the forecast by record index. Use 999 random whole-event phase rotations of b shared across all four coordinates. They preserve all intensities, coherent magnitudes and relative phases within that event's tail. Report the plus-one fraction with at least the observed pairing accuracy. Use the same rotations across windows. Also use a fixed one-event circular shift of the tail order within each group. These are diagnostics, conditional on the fitted templates.

A hypothetical ±1 operation on each entire resolved tail changes the complex projection sign while preserving every intensity sample. For an equiprobable hidden sign the matched receiver's expected readout accuracy in this ideal replay is exactly the observed positive-projection fraction. The intensity-only receivers have no information about that sign. This post-recording operation also rotates receiver noise. It is an upper-level receiver test rather than a physical path isolation or a measured transmission. Separately simulate a fixed, ordinary linear response and a random phase response with identical tail powers. Draw independent receiver noise on both projections. This shows which results natural propagation can produce.
