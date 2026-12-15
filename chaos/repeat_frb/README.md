# A hidden rule or a coherent echo in FRB 121102?

**None of three predictions transferred.** We tested one repeating source at two telescopes in different years. FAST supplies event times and fluences. Green Bank supplies actual complex voltages. These observations cannot establish a common clock across instruments.

| Measurement | Early fit | Later data |
|---|---|---|
| FAST fluence thirds | Learn allowed next ranks from 683 events | −0.00928 bits per prediction over first order, empirical p = 0.446 |
| FAST phase within activity groups | Peak at 0.844934082 Hz, power 2.673 | Power 1.005 in 17 groups, empirical p = 0.444 |
| GBT field repetition within bursts | Brightest event selects 163.84 µs | 0 of 4 beat the local background and scrambled phases |

A bright irregular emitter could carry information by selecting among allowed transitions or repeating an unpredictable field segment after a controlled delay. Each prediction requires a stable readout through propagation and incomplete detection. Natural clustering, plasma paths and electronics can imitate structure. No test establishes deterministic chaos, identifies a sender or decodes a message.

[Plan](protocol.md) · [Measurements, sensitivity and sources](methods.md) · [Five pulses](bursts.csv) · [FAST groups](epochs.csv)

Run `python -B verify.py` offline. To rebuild with public data, run each line from this directory. The cache under `scratch/` is ignored. The two training commands write local discovery records. The validation commands check them before scoring. Training-file checksums are provenance aids and have no external timestamp.

```sh
python -B arrivals.py train
python -B arrivals.py validate
python -B checks.py
python -B volts.py train
python -B volts.py validate
python -B dilution.py
python -B verify.py
```

Tested with Python 3.14.3, NumPy 2.4.4, SciPy 1.18.1 and Requests 2.32.5. The compact verifier recomputes FAST folds and score controls, checks the voltage summaries and tests a synthetic complex echo. Re-extracting radio samples needs network access or the original range cache.
