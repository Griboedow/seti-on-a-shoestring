# What the experiment can test

The [2022 experiment](https://www.mdpi.com/2304-6732/9/12/977) and [2024 follow-up](https://www.mdpi.com/2304-6732/11/12/1103) study logical outputs while the digital level is applied. The laser can switch among periodic emission patterns. Here we ask whether **four pump periods after the digital level falls to zero** distinguish the preceding pulse strength, while matched pre-pulse and late zero samples carry less information. The harmonic pump remains active. This does not require deterministic chaos.

Our earlier [transistor study](../laser_control/README.md) had a continuing drive. The [excitable laser](../controlled_response/README.md) had separate input and output sweeps. This dataset records the digital sum and optical intensity in paired files. It does not record independently randomized pulse strengths within one file.

## Data

José Luis Echenausía Monroy, S. Afanador-Delgado, Guillermo Huerta Cuellar, J.H. Garcia-Lopez and Rider Jaimes-Reategui. [Numerical and Experimental Data of the Implementation of Logic Gates in an Erbium-Doped Fiber Laser (EDFL)](https://data.mendeley.com/datasets/ctnhmgbrzz/1), Mendeley Data v1 (2022), DOI 10.17632/ctnhmgbrzz.1, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The compact samples are our pulse selections, time integrals and quantization. Only the experimental directory is used.

The [data paper, sections 2 and 3.2](https://www.mdpi.com/2306-5729/8/1/7) describes 500 kSa/s and three successive columns with 500,000 samples each. Actual files use 400 through 600 for 40 through 60 kHz. We check and remove one additional identical extreme row at the end of each column. The separate time file has zero bytes. We keep column order but do not bridge the boundaries because the digital schedule jumps in phase.

The digital sum has three levels. In the pilot it repeats near every 1,000 samples. Both substantive returns to zero generally come from the middle level. The long isolated pulse follows a zero plateau and lasts about 133 samples. The other middle plateau lasts about 33 samples after a high state. Comparing those two as different voltages would mislabel the data. Instead match the **same long zero–middle–zero history** at digital settings 4 and 8 (nominal 0.4 and 0.8 V full scale). The actual preceding level is about half of each full span, measured in the archived channel.

The pilot used both channels at 40, 44, 52 and 60 kHz. We also inspected digital schedules at 41, 42, 43, 46, 50 and 54 kHz. The remaining optical traces are held out. The panel covers 40–44 kHz at 1 kHz spacing near the reported gate examples and 46–60 kHz every 2 kHz. It requires about 747 MB for 52 files.

