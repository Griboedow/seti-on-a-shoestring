# How much phase information must a pulsar receiver retain?

**Three bits per angle preserved the average performance of a simulated sign receiver to within two percentage points in every tested section. They still changed 16 of 196 individual decisions on new pulses.** This result assumes exact magnitudes, calibrated filters, a known time window and a fixed convention for phase zero. [Allowing every possible phase origin](../phase_rounding/README.md) raises the required precision.

We tested a possible reference for a transmitter that could change the delayed emission of PSR B1937+21 while leaving the prompt pulse intact. An observer with both signals can compare their phases even when the incoming waveform is unpredictable. Scattering alone produces a delayed response. The archive gives no control over either path, and these data show no sign of deliberate changes.

## What was measured?

We used 4,224 selected giant pulses from [Mahajan's Arecibo release](https://doi.org/10.5281/zenodo.7901384), recorded on two dates at eight frequencies. After separating calibration pulses, exclusions and incomplete coverage, 2,302 decisions were available for development and 196 for confirmation. The last 192 catalogue entries we selected on each date were new to this analysis at all frequencies. The [acquisition audit](acquisition.md) documents the additional 6,190,452,264 bytes retrieved. The earlier central-directory read also contains the last 3,137 bytes of the final member. This overlap in downloaded data does not duplicate any pulse in the scores.

For each band and each circular polarization, we fitted filters on twelve reference pulses in the preceding frame. We compared the prompt projection P and the delayed projection T from 448 to 608 µs after the reference time. The primary method trained the two polarizations separately. Each observation was tested with both possible signs applied to the delayed projection. Their **simulated success fraction** is the fraction of measured positive sums of Re(conj(P) T), plus half of any ties. The earlier time window provides a control. No astrophysical bit labels are known.

| Section and MJD | Scored pulses | Sign of real part only | 8 angles, equal weights | 8 angles, full weights | Continuous, full weights | Earlier window, full |
|---|---:|---:|---:|---:|---:|---:|
| Development 58245 | 1,158 | 65.8% | 73.5% | 76.8% | 78.3% | 52.1% |
| Development 58298 | 1,144 | 67.3% | 76.0% | 77.0% | 78.1% | 47.1% |
| Confirmation 58245 | 98 | 69.9% | 77.6% | 83.7% | 82.7% | 48.0% |
| Confirmation 58298 | 98 | 60.2% | 64.8% | 67.3% | 66.3% | 42.9% |

The second confirmation date missed the 70% requirement. Each held-out estimate used just five frames. The descriptive frame interval for the gain over the one-axis vote spans −6.8 to +19.4 points there. With the jointly trained filters the full comparisons instead gave **84/98 and 80/98**, exceeding the registered thresholds on both dates and in development. This was the secondary method. Pooling two measurements of a similar scattering response can help even when there is no control signal.

The [single-pair bound](confirmation_bound.csv) asks a different question. For one band and hand at a time, the best fixed map of the two real signs got at most 57.1% and 52.4% on the two confirmation dates, even with access to the labels for choosing the map. A complex product scored 58.5% and 55.7% before pooling. Combining sixteen pairs adds information outside this bound.

## Does one polarization supply a second reference?

Opposite ±45° rotations of the delayed hands would be readable through the product of their matched responses. A common rotation of both delayed hands cancels exactly. In practice the primary method gave 59.4% and 60.2% in development, then 58.2% and 59.2% on new events. The required 65% and ten-point advantage over the earlier comparison did not transfer.

We looked for a shared choice of rotation in alternating groups of four frequencies. The measured signs agreed in **42/98 and 55/98** held-out pulses. No date qualified. Even with complete artificial rotations shared by both frequency groups, **zero of 24** messages passed in each section and fit. The joint choice swaps both signs together, so many replays share the same count of agreements. This particular search lacks sensitivity to a real switch. The result cannot exclude that mechanism.

## Audit

The [design](protocol.md) and [implementation](implementation.md) describe all thresholds. See the [development](development_outcomes.csv) and [confirmation](confirmation_outcomes.csv) results, [accuracy by method](confirmation_accuracy.csv) and [rotation tests](confirmation_trials.csv). The [acquisition](acquire_lock.json), [model](model_lock.json), [development](development_lock.json) and [confirmation](confirmation_lock.json) hashes are local records.

Run `python verify.py` here to regenerate the scores from complex projections, verify earlier byte records and check the filters on small samples with a direct singular value decomposition. After [retrieval](acquisition.md), `python verify.py --raw` checks both dates from compressed voltages. `python comparisons.py --development --confirmation` replays the tables. The tracked projections, samples, times and tables are derived from Nikhil Mahajan, *PSR B1937+21 Giant Pulse Baseband Data Release*, v1, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [paper](https://arxiv.org/abs/2305.13274) discusses the processed voltages and ordinary scattering.
