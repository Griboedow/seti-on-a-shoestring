# Four-pulse response pilot

Run `python pulsar_test.py` with NumPy. The two small arrays in `windows.npz` are sufficient to reproduce the experiment offline. To rebuild the arrays, run `python extract.py` with Astropy and NumPy. The extractor reads two checksummed ZIP byte ranges (28.35 MB total) from Zenodo, or the same prefixes cached locally as 01.segment and 02.segment. It verifies sample continuity and decodes each PSRFITS intensity profile with its own scale and offset.

## Source and transformations

Michael Keith (2026), [Thousand Pulsar Array Single Pulse Census Data](https://doi.org/10.5281/zenodo.18980772), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [MeerTime processing and data description](https://arxiv.org/abs/2606.10807). We transformed the calibrated, frequency-averaged .spCF pulse stacks into four mean Stokes-I measurements per rotation. Columns are on-pulse, pre-pulse reference, early response, late response. The table gives Python-style half-open phase bins out of 1024 per rotation.

| Pulsar | Observation UTC | Rotations | Main pulse | Reference | Early | Late |
|---|---|---:|---|---|---|---|
| J0835-4510 | 2020-04-11 20:55:11 | 3433 | [481, 537) | [64, 128) | [601, 633) | [697, 729) |
| J0953+0755 | 2019-09-29 05:05:47 | 803 | [607, 760) | [64, 128) | [824, 856) | [920, 952) |

The main pulse window comes from the archive pipeline. The reference and response windows fit inside its off-pulse regions. All numbers are instrument units. This pilot tests a response within the telescope beam, in two particular time windows in the same rotation as the fourth pulse. It assumes that a hypothetical responder can measure nearly the same pulse fluctuations and that the net delay fits these windows. Frequency averaging and the applied dispersion correction can dilute a response arriving by a different path.

## Test

For each consecutive group of four rotations, subtract the reference from the main pulse intensity E. The key is sign((E2-E1)(E4-E3)). Model a bit held for eight such groups (32 rotations). Its sign determines whether a positive key predicts the early window or the late one after pulse 4.

D is early minus late intensity on the fourth rotation. Center and divide D by the training median and robust standard deviation (1.4826 times median absolute deviation), then clip to [-4, 4]. Sum key times D over odd groups in each 32-rotation block to estimate its bit, and independently over even groups. The test statistic is the cosine similarity of those two vectors of block estimates. The sign agreement count is descriptive only.

Use 3392 and 768 rotations respectively to obtain equal halves of 1696 and 384 rotations, with a split that is a multiple of 32. For each half, reserve one block worth of samples for unknown alignment, ensuring all offsets yield equal block counts. Pick the best of 32 candidate offsets in the first half, then lock it. The second half yields 52 and 11 evaluated blocks. For the one-sided comparison, rank the observed score among all circular shifts of the second-half response relative to the second-half pulse keys, including zero. Multiply this tail fraction by two for the two pulsars, capped at one. This assumes approximate shift invariance of the background. Nonstationary interference or intrinsic pulsar structure can violate it. These are exploratory reference probabilities within this model, without a correction across other model families.

## Controls and interpretation

The injection adds a positive shift to the early or late gate, represented as a signed change of the difference D. Its sign is chosen by multiplying the measured key by an independent random bit per 32 rotations. The matched control replaces the measured key with unrelated random signs. Both use a random starting offset, the same recorded noise and the same amplitude. Each of the 64 trials per amplitude runs the full training search again and uses 199 randomly chosen nonzero held-out shifts plus zero for speed. The detection threshold is 0.05 after adjusting for the two sources. Repeated injections characterize sensitivity on these two fixed backgrounds only.

See `result.txt`. Neither source showed a clear association in these windows. At half a robust standard deviation, 62/64 Vela injections and 17/64 J0953+0755 injections crossed the detection threshold. The corresponding scrambled controls crossed 0/64 and 1/64 times. This limited sensitivity cannot exclude other geometries, levels, delays, or transmission rules.

Two related experiments are [Dawson et al. on shared pulsar randomness](https://arxiv.org/abs/2201.05763) and [Ravi and Deshpande on correlations in interstellar scintillation](https://arxiv.org/abs/1706.08896). Neither paper reports this four-pulse response test.
