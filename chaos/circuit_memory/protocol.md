# Can a short record reveal which way the coupling was swept?

[Leyva et al. (2012), Fig. 4](https://doi.org/10.1103/PhysRevLett.108.168702)
already established wide phase synchronization hysteresis at an internal
resistance of 70 kΩ and a continuous transition at 55 kΩ in a six-oscillator
star. [Miller et al.](https://people.eecs.berkeley.edu/~chua/papers/Miller99.pdf)
discussed binary memory using synchronization states. The repository's
[earlier circuit control](../laser_control/sources.md) concerns a different
drive and mentions a different two-oscillator collection. This is a readout
test on [the original star recordings](https://doi.org/10.5281/zenodo.14146078).
Only archive inventories and the format, endpoints and CRC of R70 experiment
2 file 1 were inspected before this plan. No synchronization was measured.

**Prediction.** At an intermediate nominal setting the sign of the preceding
sweep can be read from 1,024 samples of three simultaneous voltage channels.
A fixed calibration should transfer to a separate sweep and to three other
channels. Farther away, and at the same indices in the 55 kΩ control, the
direction should be much less readable. Test separately whether a shared
phase reference improves on one channel and on ordinary sinusoids.

1. The repository describes 101 upward settings followed by a downward sweep.
   Its text also refers to 201 files named ST_X. The archives actually have
   Muestra_1 through Muestra_202 in each populated experiment. Pair upward
   file i with downward file 203−i. Do not assign absolute coupling or a
   physical sampling interval from file order. The paper gives a nominal
   step of 0.00075 but no verified file-to-coupling origin. Check ±1 file
   uncertainty in the descending match on the inner three target settings.
2. Use the first 8,192 rows per file, eight disjoint 1,024-row blocks. Read
   the first three columns for calibration. Center each block and derive
   unit analytic phases by a Hilbert transform. For each of the three pairs
   take the magnitude of the mean phase difference phasor over the middle
   896 rows. The joint feature is the median of these magnitudes. Also
   record each channel's mean, standard deviation and strongest non-DC
   Fourier bin under a Hann window. A restricted periodic benchmark replaces
   each centered trace by a cosine at its strongest bin with fixed phase,
   then applies the identical joint feature. It has access to the observed
   frequencies. This asks if those frequencies alone can reproduce the
   discrimination, without assuming independent physical oscillators.
3. On R70 experiment 2 only, sample upward indices 1, 6, …, 101 and their
   descending partners. Among interior indices 6 through 96, select the
   center with largest descending minus ascending median joint feature,
   earliest on ties. Use the center and its two neighbors on either side.
   The two distant controls lie 15 steps to each side, clipped to 1–101.
   Record the selected center before opening any validation records.
4. For each feature use the midpoint of the two training medians over all
   five settings, with higher values predicting the branch with the
   higher median. If the two medians coincide always predict upward.
   For single-site features pool the three training channels, then read
   each validation channel individually. Freeze thresholds on R70 experiment
   2 and also train an independent R55 control at exactly the same settings
   in its experiment 2. Use experiment 3 once with no refitting. Report
   the original triplet and the disjoint triplet (columns 4–6) separately.
   Also apply the fixed R70 reader at distant settings and at R55. No
   calibration of gain, clock or channel identity on the second sweep.
5. Score balanced accuracy (mean recall across the two directions) and
   separate settings. Require the R70 joint reader to reach 0.80 on both
   triplets and 0.75 on at least four of five settings in each. For locality
   require at most 0.65 on the pooled distant pair and both R55 controls
   in each triplet. Separately require a margin of 0.10 over the strongest
   individual mean, scale or frequency and over the periodic benchmark
   for a claim of extra information in the measured joint phase. For the
   indexing check require at least 0.75 on the inner three settings at
   both offsets. Report failures and do not move the window.
6. Treat neighboring blocks as dependent repeated measurements. There is
   one validation sweep per resistance. A common digitizer, gain or thermal
   drift and experiment order can confound the direction. A change localized
   near one coupling would be harder to explain by uniform drift, but this
   experiment cannot separate all history effects. These are stored voltage
   records, with no arbitrary bit writes or measured retention after a pause.
   No inference about astronomical communication or an energy advantage.
