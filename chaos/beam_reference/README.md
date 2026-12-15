# Can a shaker distinguish a phase doubler from ordinary locking?

**Both models score almost equally on the recorded drive, whatever the beam does.** In two laboratory sweeps the drive alone bounds the possible difference in mean cosine scores by 0.00286 and 0.00062. The experiment also shows why the location of a reference sensor matters. With no third harmonic commanded, a real force transducer saw a third harmonic over four times as large as its fundamental.

[Raze & Kerschen](https://doi.org/10.1016/j.ymssp.2025.112670) measured a nonlinear beam driven by an electrodynamic shaker. They found ordinary subharmonic motion near 22 Hz under drive near 67 Hz. We used the amplifier input, force at the shaker, voltage at its terminals and a laser velocity measurement. We developed the measurement on record 004 and fixed the [protocol](protocol.md) before reading the other two waveforms. The authors had already published the resonance jumps.

## Why the sweep cannot separate the models

Each 0.4 s group supplies four drive phases $p$ and three laser phases $q$, omitting laser slot 2. Write $R=2q_0-3q_1+q_3$ and $D_j=p_j-2p_{j+1}+p_{j+2}$. The [ideal negative doubler](../pump_reference/README.md) predicts $3R=3D_1$. Ordinary 1:3 locking predicts $3R=2D_0+D_1$. The two predictions differ by twice the third difference of drive phase. A linear frequency sweep has zero third difference. For arbitrary motion, the absolute difference in mean cosine scores cannot exceed $2\langle|\sin(\Delta^3p)|\rangle$.

| Validation run, strong groups | Groups | Doubler score | Lock score | Maximum possible gap |
|---|---:|---:|---:|---:|
| 006, initially up | 76 | 0.94846 | 0.94840 | 0.00286 |
| 007, initially down | 73 | 0.96687 | 0.96688 | 0.00062 |

A large corrected score needs no unusual dynamics. Even shifting the correction to the next group gave almost the same answer. In a **simulation** we added a 30° bend of either sign to the last drive reading and gave each model its predicted response. The receiver identified each model in 148/152 and 142/146 trials. The apparatus did not receive those commands.

## A separate sensor can reflect the response

During low-tone drive alone, the measured input's median third-to-first amplitude ratio was below 0.00001 in both runs. The force ratios were 4.54 and 4.53. The force third harmonic tracked three times the laser phase with concentrations 0.998 and 0.999. The beam and shaker interact. A downstream phase measurement alone cannot establish which frequencies an external source applied.

[Measurements and limitations](details.md) · [Data and provenance](design.md) · [Support](support.csv) · [Amplitudes](amplitude.csv) · [Phase results](phase.csv)

Run `python verify.py` offline with NumPy and requests. Add `--raw` and h5py to check the original [Figshare recordings](https://doi.org/10.6084/m9.figshare.28248767.v1), about 245 MB, cached under `scratch/`. Only derived statistics and packet contrasts are distributed here.
