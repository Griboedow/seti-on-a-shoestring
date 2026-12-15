# Can a burst serve as its own phase reference?

**Yes, over part of its scattering tail.** Given two giant pulses from PSR B1937+21 and their two delayed tails in unknown order, a receiver using complex voltages matched **72 of 94 pairs** correctly. With the same windows, total intensity gave 40/94 and weighted intensity gave 41/94. Chance would average 47.

We learned the local response of the interstellar medium from 22–24 earlier pulses per group. On a new pulse, the first 160 µs supplied the unknown phase of its excitation. We then predicted the phase of a different part of the scattered field, at delays of 448–608 µs. Correct matches were 40/47 and 32/47 on the two Arecibo dates.

![Comparison of field and intensity receivers, measured relative phases and calibration timing for eight groups of giant pulses](reference.png)

**What matters is the shared excitation.** A follow-up receiver looking for a single delayed replica got 46/94. Using two learned filters and retaining just their output angles gave 75/94. Ordinary multipath propagation of an impulse can preserve that relationship through a complicated, noise-like response. The experiment requires neither a predictable pulsar phase nor evidence for deterministic chaos.

The published, farther scattering feature at 2.42–2.65 ms gave 44/94 and 48/94 under two drift conventions. These short calibrations could not use it as a reference. All eight groups contributed measurements during the first ten seconds after calibration. The [observed time coverage](age.csv) does not determine the reference lifetime.

**No transmitted bits were identified.** The 72 correct assignments are matches between measured pulse segments. A separate hypothetical sign flip on a whole tail would be readable in 142 of 188 cases under ideal replay. The real recordings already show a preferred relative phase without any switch.

[Data and interpretation](methods.md) · [Frozen test](protocol.md) · [Pair scores](pairing.csv) · [Additional controls](controls.csv) · [Public voltages](https://doi.org/10.5281/zenodo.7901384)

Run `python verify.py` offline with NumPy and SciPy.
