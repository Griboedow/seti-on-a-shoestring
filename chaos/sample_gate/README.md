# Can a shutter send data while open for exactly half of each frame?

**Yes in a replay of a measured chaotic laser.** A receiver seeing just one brightness per frame read 80.0% and 81.8% of individual simulated bits on two later sections. Using six frames per bit and alternating which half to pass raised this to 97.4% and 99.1%. Repeating the same choice for all six frames gave about 50% in an isolated word.

![Two shutter schedules and simulated bit accuracy on measured light](shutter.png)

The engineering constraint is a switch that can choose the time of transmission while its open duration is fixed. The receiver has a frame clock but cannot resolve the two halves. Unequal brightness at those times changes the delivered energy. A fixed open time **does not fix the transmitted power**. No actual shutter was applied to any source. All messages were generated in software after recording.

## One bit per frame

When the bit is b, pass sample 2k+b of the source. The gap between observations becomes 2 plus the change in b. A variable but predictable source can reveal the gap. A receiver cannot tell the choices apart for independent, identically distributed samples. Both receivers learn from a separate, full-resolution training record. Each reads the center of five consecutive integrations without any clean pilot frames in the message.

| Input and receiver | Section B | Section C |
|---|---:|---:|
| Laboratory laser, local neighbors | 80.0% | 81.8% |
| Same laser, Gaussian likelihoods | 65.3% | 66.0% |
| Half contrast, local | 71.8% | 72.7% |
| No contrast, equal-prior decision | 50.0% | 50.0% |
| 19 matched surrogates, median after calibration | 62.1% | 60.9% |
| Shuffled samples, local | 51.1% | 51.1% |
| Repeating 256-sample source, local | 96.0% | 96.0% |
| Same repeating source, known cycle phase | 99.7% | 99.8% |

Each column has 1,020 scored center bits. The source is the [Santa Fe A laser](../reference_prediction/README.md) with a 1% synthetic log error. Its full-contrast local reader passed the [predeclared advantage](protocol.md) against the Gaussian and surrogate benchmarks. Surrogates kept the section histograms exactly, with 3.1–4.0% relative Fourier amplitude mismatch at worst across each host's sections. None beat the measured source. A learned periodic table did better still. With no fixed-duty constraint, zero background and purely multiplicative noise, opening or closing a whole frame would be perfectly readable for positive input.

On [five Kepler stars](sky.csv), neither reader reached 75% in both visits and reductions. A [larger TESS screen](../gate_stars/README.md) found one initial success, Beta Pictoris, that fell below 75% in disjoint sections.

## Six frames per bit

Two isolated constant words have the same distribution on a stationary source. One is simply the other sampled one tick later. An alternating word creates gaps of 3, 1, 3, 1, 3 ticks. Its complement gives 1, 3, 1, 3, 1. This also cuts the number of shutter transitions inside a word from eleven to six. At the same open time and word length the resulting [accuracy difference](repeat.csv) can be large.

| Alternating word | B | C |
|---|---:|---:|
| Laser, local | 97.4% | 99.1% |
| Laser, Gaussian | 93.8% | 92.6% |
| Laser, compare odd and even gap energies | 78.8% | 81.2% |
| Laser, local with a simulated mean of 100 photons per passed tick | 93.8% | 96.2% |
| Periodic control, local | 100% | 100% |
| MV Lyrae, Gaussian on aperture flux | 84.0% | 80.3% |
| MV Lyrae, gap energy on aperture flux | 80.4% | 80.4% |

We tested both possible words per measured block. These share the underlying light. The laser met the 90% accuracy goal but missed the [required five-point lead](repetition.md) over the Gaussian in B. Even the Gaussian on matched surrogates reached medians of 83.8% and 82.6%. Ordinary temporal correlation can support alternating words.

MV Lyrae met the 80% target in both flux reductions for the Gaussian receiver and the untrained energy comparison. The local reader missed it in C. A [blind clock search](../mv_gate/README.md) used the rest of the same three monthly records. The phase did not transfer, and even strong simulated clocks were hard to acquire. An astronomical sender would need to control a substantial fraction of the incoming light on this schedule.

## Reproduction

Run `python verify.py` here to check the pinned inputs and result hashes, audit the saved [single-bit scores](decisions.npz), and recalculate both Kepler benchmarks. `python experiment.py --fetch` retrieves the source laser through the [pinned loader](../reference_prediction/laser.py) and checks the first experiment. `python verify.py --raw` replays the complete laboratory calculations as well. `python figure.py` regenerates the figure. The [first plan](plan.json) and [second plan](repeat_lock.json) include the analysis code. All candidate settings and sample counts are in [lab.csv](lab.csv), [lab_coverage.csv](lab_coverage.csv), [coverage.csv](coverage.csv), [repeat.csv](repeat.csv) and [exposure.csv](exposure.csv).
