# Looking for input and response in an open experiment

The [laser replay](../reference_prediction/README.md) measured prediction on a free trajectory and applied a simulated shutter downstream. The [phase-window replay](../phase_window/README.md) and [companion calculation](https://github.com/Griboedow/chaos-attractor-lab/blob/main/docs/frontier-control-channel.md) imposed the growth law. Earlier [control experiments](https://doi.org/10.1103/PhysRevLett.73.1781) established communication using small interventions. Here we want a recorded external drive, a simultaneous physical response, delayed measurements and a comparison with an ordinary operating mode.

## Chosen experiment

Fu L, Antonacci Y, Zhao M, Martinez-Tejada LA, Ito H, Yao D, Valdes-Sosa PA, Yoshimura N, Frasca M, Minati L. [Experimental synchronization between neuroelectrical activity and an elementary electronic chaotic oscillator](https://doi.org/10.1016/j.chaos.2025.117268). Chaos, Solitons and Fractals 201 (2025) 117268. [Minati, Zenodo 15847167, v1](https://doi.org/10.5281/zenodo.15847167), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The transformations below are ours. We use measured circuit voltages. There is no analysis of people or clinical condition.

The authors studied synchronization of an analog oscillator to a band-limited external waveform. Our question is whether a small, unexpected part of the **measured input** is more distinguishable at a delayed output sample than immediately, and how this compares with a periodic setting. The applied waveform is continuous. It does not provide isolated, randomized impulses. A measurement of response to its innovations may reflect filtering, repeated forcing or ordinary phase lag.

Use all nine recordings in the plugboard archive's `Coupled/Different chaotic states` directory. The filenames indicate nominal 5, 10 and 15 Hz circuits in three settings each. Two settings have explicit chaotic and periodic labels at every frequency. A third file at each frequency has a duplicate identified by size and CRC in `PLV0.5squence/EEG_Uc1`. Its second column is the oscillator capacitor voltage, with the input first. Use the same wiring convention throughout, verifying spectral behaviour and drive consistency. The unlabeled 10 Hz third setting is kept separate. These labels describe operating points. Forcing may alter the dynamics and circuit settings may change gain as well as dynamical regime.

We inspected archive names, the uncoupled data description, a separate PCB trace and 20 s of the 10 Hz chaos2 and periodic plugboard recordings. The remaining selection work will use the drive channels and only early development portions of the response. Fit and freeze a numerical receiver before scoring reserved responses. The stored reductions will be means of consecutive 100 raw readings at 10 kSa/s. Treating every sample as a new independent command would overstate the evidence.

## Other available archives

* [Three coupled semiconductor lasers](https://doi.org/10.5281/zenodo.23924488) supply feedback and operating parameters. Feedback between lasers is endogenous. The metadata did not establish independently timed perturbations for this test.
* [Two coupled Rössler circuits](https://doi.org/10.5281/zenodo.15305560) have extensive parameter sweeps with bidirectional coupling. Each oscillator can feed back into the other.
* [An electronic observer](https://doi.org/10.5281/zenodo.14759181) uses stepped biases and initial states. These probe changes in operating conditions. We sought a time-varying input within a run.
* The PCB archive of Fu et al. has three response files, with no explicit periodic counterpart. The plugboard archive allows a stronger same-apparatus comparison.

