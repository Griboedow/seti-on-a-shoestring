# When the drive phase must be measured

**The simulated receiver recovered 91.55% of signs while observing the signal and its fluctuating pump, versus 49.79% using the signal alone.** Both used the same total measurement precision budget. These 65,536 signs came from 4,096 continuous runs of a tuned nonlinear oscillator, with 16 successive packets each. We averaged decisions over a specified noise distribution. No independent physical pump has been identified on the sky.

![Sign recovery as a function of drive jitter and pump sensitivity](reference.png)

## Why it works

The [model](https://doi.org/10.1134/S1063784210120017) transfers phase between two modes. We changed its drive to test a specific consequence of the [approximate negative doubling law](protocol.md). Of four phase measurements q, the third is lost. For equal input signs s = ±1 and kick δ = π/32, the ideal remaining contrast is

    2q₀ − 3q₁ + q₃ = 4sδ + γ₀ − 2γ₁ + γ₂  (mod 2π).

The last three terms come from the successive pump phases. A constant phase or a steady advance cancels. An independent uniform pump phase at the middle transition alone makes this contrast uniform, even if the other two pump phases are known. Measuring p₁, p₂, p₃ at the ends of the pump stages restores the decision by subtracting p₁ − 2p₂ + p₃. An arbitrary offset and slope on that channel also cancel. Even knowledge of p₂ modulo π suffices. A complete blackout that removes both q₂ and p₂ would defeat this correction.

## What it costs

A unit of exposure gives independent Gaussian errors of π/64 on the signal and π/(64ρ) on the reference. Split three units in proportion to absolute contrast weight divided by relative sensitivity. This minimizes decision variance under the [resource model](protocol.md). At equal sensitivity the signal receives 60% of the budget and the pump 40%. The passive comparator has no pump and receives all three units. We allowed it the best time for its single kick under the [same gap and affine drift](../kick_reference/README.md).

| Independent uniform pump | Visible | Signal alone | Both at ρ = 1 | Free exact reference | Corrected RMS before read noise |
|---|---:|---:|---:|---:|---:|
| Original oscillator | 86.96% | 43.82% | 70.89% | 74.23% | 18.51° |
| Fast tuning | 100% | 50.32% | 89.31% | 96.39% | 7.81° |
| Slow tuning | 100% | 50.38% | 91.56% | 98.88% | 1.03° |
| Slow, continuous | 100% | 49.79% | 91.55% | 98.88% | 1.04° |

Each of the first three rows uses both signs on 4,096 paired starts. An absent reading counts as a loss. RMS uses only visible samples. The passive benchmark is 87.59%. On the continuous runs, halving reference sensitivity yielded 83.73%, the ideal crossover ρ = 2/3 gave 87.43%, and doubling it gave 95.71%. At a 6° Gaussian pump spread, reading only the slow oscillator scored 89.44%. At 9° it fell to 81.85%. An affine phase evolution yielded 98.88% without a correction. The primary predictions held. The original design missed the passive benchmark even under exact correction.

The conclusion depends on the small control bound, a known packet clock, independent read errors, a preexisting powered oscillator and a separate visible drive. The [power comparison](../pump_budget/README.md) used a fixed drive phase. Here phase jumps at switches may incur additional costs. The passive benchmark does not include active gain or extra commands. A third harmonic measured on a light curve may simply track the waveform's own timing. It cannot establish a second oscillator by itself.

## Replay

* `python -B verify.py` checks pinned inputs and arrays, generates the [scores](scores.json) in memory, and evaluates the uniform-drive decisions independently by the Fourier series of a smoothed square wave.
* `python -B verify.py --cpu` adds eight DOP853 packet comparisons per setting. The largest deviation was 0.000042 rad. For doubled GPU step rate the maximum over jointly visible comparisons was 0.000098 rad. The prescribed limit was 0.003 rad.
* `python -B dynamics.py` runs the double-precision OpenCL solver and checks the existing arrays. `python -B evaluate.py` prints the metrics. `python -B figure.py` redraws the plot with Matplotlib. GPU arithmetic and plot bytes can vary by platform.
