# What the receiver can and cannot distinguish

## Matching the hardware runs

The [archive](manifest.json) contains the input monitor and capacitor voltage. For the six scored records, the best integer alignment put their external waveforms within correlations 0.975 to 1.000 in the held-out sections. Correlations of their separately computed innovations exceeded 0.91. Input amplitudes differ substantially across nominal frequencies. Each comparison uses its own frequency pair. A label such as “periodic” describes the experimental setting before forcing, without guaranteeing a periodic response under external drive.

At 15 Hz the pilot input surprise had RMS 18.9 mV, 11.3% of the drive's standard deviation. The pilot slope from that surprise to the output 130 ms later was 4.79 V/V. Its later estimates were 5.56 and 5.39. The periodic setting gave 5.37 and 5.05 at the same lag. Predicting the drive itself 70 ms later gave 5.04 and 5.05. A large predictive slope can come directly from the shape of the external waveform.

Using the recorded future drive only as a diagnostic, we predicted the original surprise with [held-out R²](scores.csv) of 0.9960 and 0.9968 in the 15 Hz setting. Those samples are excluded from the sign receiver. A second presentation of the [same waveform](repeats.csv) gave input-surprise correlation 0.987 but output-residual correlation 0.423. The two measurements share the drive and differ in phase, initial conditions, internal dynamics and measurement errors. Their difference does not isolate a perturbation.

The 5 and 15 Hz delayed associations each had a family shift rank of 0.001. At 10 Hz the rank was 0.015 but the second section fell below the 55% accuracy requirement. A shift removes synchronization to the actual applied signal. It does not distinguish an ordinary filter from chaotic dynamics. The physically driven periodic comparison addresses that ambiguity more directly.

## Why the location of noise matters

The model assumes that a hypothetical command error entering at the input has exactly the same projection gain as the desired change. Dividing the measured output residual by this gain returns the input error unchanged. Only downstream readout noise becomes cheaper with increasing gain. An ordinary amplifier with the same residual and gain would give the same equivalent error.

With 20 mV of extra readout noise and 10 mV of input noise, the 15 Hz circuit's equivalent RMS error was 37.6 and 42.4 mV. The direct path gave 22.4 mV and the continuing drive at 70 ms gave 13.7 and 14.5 mV. For this fitted model the oscillator overtakes an immediate unity path only above 36.8 and 41.9 mV readout noise. Above those crossovers the periodic and delayed-drive controls remain relevant. At 100 mV readout noise, increasing upstream noise from 10 to 200 mV reduced the oscillator's modeled sign accuracy from 63–64% to 53–54%.

These comparisons use the [observed residuals and assumed Gaussian disturbances](noise.csv). The true internal actuator coupling, input and output impedance, sensor bandwidth, uncertainty in the history and cost of obtaining the reference are unknown. The input monitor can be upstream of attenuation inside the circuit. The crossover is a common-voltage comparison under the model. It does not estimate a physical energy saving.

A stronger experiment would randomize the sign of a calibrated brief perturbation, replay the identical subsequent drive, record unperturbed controls, vary upstream and downstream noise separately, and match the ordinary setting in gain, bandwidth and output power.

## Reproduce

Tested with Python 3.14, NumPy 2.4, pandas 3.1, SciPy 1.18, requests and Matplotlib. Work in this directory.

* `python verify.py` needs no network. It checks the input receipts and disjoint time coverage, repeats all forecasts, controls and calibrations, and independently fits each reported decision by augmented least squares.
* `python archive.py pilot` retrieves nine members by HTTP byte range from the [Zenodo archive](https://doi.org/10.5281/zenodo.15847167). It checks ZIP metadata, member CRCs and the saved SHA-256 digests, then reproduces the drive and development arrays. Original members remain in ignored `scratch/`. The whole ZIP is not required.
* The original sequence then ran `python receiver.py freeze`, `python archive.py holdout`, and `python receiver.py score`. The latter two stages require the [lock](lock.json). Extraction averaged each consecutive group of 100 raw readings. Compressed arrays contain single-precision volts sampled every 10 ms. The two primary settings are labeled `chaos2` and `periodic`. The third, `reference`, documents channel ordering and supplies no validation evidence.
* Use `python verify.py --cache` to repeat the reductions from all nine cached CSVs. `python figure.py` regenerates the plot. Text digests normalize CRLF to LF. The plot's right panel uses the four discrete input-noise settings, averaging B and C equally.

