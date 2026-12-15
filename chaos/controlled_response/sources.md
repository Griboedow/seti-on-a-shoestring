# Search for isolated perturbations

[The transistor receiver](../laser_control/README.md) recovered detail from a continuous drive. A later segment of that drive alone carried the detail. We searched for a brief external stimulus followed by a quiet interval, measured output and matched empty times. An operating point with demonstrated chaotic dynamics, a matched periodic regime and randomized sham interventions would make a stronger test.

## What the public files contain

* [Tiana-Alsina and Masoller, pulsed and sinusoidal feedback laser](https://doi.org/10.5281/zenodo.6323110). The pulsed ZIP directory has 3,150 experimental MATLAB files after excluding macOS metadata. Gain settings run from 30 to 100. None is zero. The first 25.5 mA, 1 MHz, gain 100 file contains a single 10,997-element interval vector, `idi_out`. Without a pulse monitor, absolute input trigger or omission record we cannot identify a no-pulse trial at the same clock phase. [Related spike analysis](https://pubmed.ncbi.nlm.nih.gov/38558042/). The [companion sinusoidal archive](https://doi.org/10.5281/zenodo.5913506) lists 1,550 MATLAB files with nonzero drive settings.
* [Puts et al., InP laser](https://doi.org/10.4121/30caa1da-2cc3-4f61-b1da-6b8efce8bed2.v1). We checked the public ZIP directories and source scripts. Fig. 6 contains 1,509 NumPy data members, Fig. 7 contains 4,444, and Fig. 8 contains 240 for double-pulse recovery. The Fig. 11 map shows approximately 100 MHz emission at 49, 50 and 51 mA with 1.2 V reverse bias and unattenuated pulse injection. This is the excitable, pulse-driven regime. The map alone supplies no time series of an autonomous periodic control at these settings.

The second archive supports a physical check of a delayed response to isolated pulses. It does **not** close the stronger question about chaotic versus periodic sources. The empty controls are genuine inter-pulse measurements under the same bias and repetition rate. There is no randomized omitted pulse at the expected trigger time. The 20 dB control still receives light.

## Prediction and provenance

The [Optics Express paper](https://doi.org/10.1364/OE.560596) by Lukas Puts, Daan Lenstra, Kevin Williams and Weiming Yao measured excitation thresholds, pulse regeneration, timing and refractory periods. A filtered input pulse lasts approximately 4 ps. Repetition is every 10 ns, long compared with the reported roughly 1 ns refractory time. The output path is separately amplified and optically filtered. The 6 GHz instrument broadens the pulses and introduces ringing. Different path lengths prevent identifying individual injected pulses with individual output pulses by record index.

Our distinct prediction concerns **two fixed reading times**. Can one separate two nonzero attenuation settings from the rise and fall of the delayed response, without refitting at each gain current, after the input peak has subsided? First verify that one delayed gate separates a triggered response from empty times and much weaker illumination. The original paper already reports a latency change with attenuation. This receiver transfer test is additional.

The pilot used the 49.0 mA data, including the 1.1 V power table and samples at 1.2 V. We have seen published summaries at other currents, the Fig. 11 frequency map, archive listings, and the authors' timing convention. Freeze the numerical test before processing the reserved waveform members at the five higher currents.

## Attribution and usage

The source is L. Puts, D. Lenstra, K. Williams and W. Yao, [Data from measurements published in “An All-Optical Spiking Laser Neuron Integrated in Generic InP Photonic Circuit Technology”](https://data.4tu.nl/datasets/30caa1da-2cc3-4f61-b1da-6b8efce8bed2), 4TU.ResearchData v1, 2025, [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). The compact gate arrays are our baseline-subtracted, interpolated and window-averaged adaptations and carry that same license. No full traces or third-party programs are redistributed.

