# Did a transmitter near Fomalhaut correct for our orbit?

**No emission prediction survived the five later dates at Parkes.** Two different frequency models gave the same negative answer. One assumed a steady clock in the Fomalhaut system. The other assumed a sender that compensated for Earth's orbital motion, leaving only the projected rotation of the receiving station.

![Earlier and later contrasts for sixteen predictions, with recovery of artificial lines](validation.png)

## What was predictable

We used [two historical entries at Green Bank](../network/selected.csv) to locate regions near 3.0504 and 3.3952 GHz. The initial slopes already disagreed with a steady clock at the star. We used the simplest harmonic relation to set the search windows. This is a speculative way to choose frequencies, with no expectation that ordinary physical emitters must use these harmonics.

The [protocol](protocol.md) preceded retrieval of the Parkes spectra. The [sixteen predictions](https://github.com/Griboedow/seti-on-a-shoestring/blob/e416541/southern/early.csv) preceded retrieval of any late power. We used 25 pairs of star and reference pointings on nine dates. Each band had 750 valid spectra of 18.25 seconds each, half from the star direction. The two bands share the same observing time.

At the exact harmonics the four reference-subtracted scores were negative in both halves. At the twelve locally selected peaks, early contrasts from **3.90 to 4.61** fell to **−1.64 to +0.90**. The highest early score of 4.61 became 0.48. The best later joint rank fraction was 0.207 before the correction for sixteen tests. Each adjusted value was one. See the [later measurements](late.csv), [dates](late_dates.csv) and [individual scans](late_scans.csv).

The negative values prompted a separate [check for a dip](deficit.md). That idea was suggested by the data. The two motion models point to quite different channels in the receiver. Combining them for that diagnostic does not correspond to one signal.

## Did the search have enough sensitivity?

We added a line to the original target integrations at a random subchannel offset using the predicted motion, the integration sweep and a 0.8-channel Gaussian response. We expressed its integrated power in units of the local single-channel scatter. We repeated the spectral reduction, searched within 6 Hz of the injected frequency and required the peak to beat the third unmodified discovery peak, then applied the time-split and reference cuts. Separate injections in the same batch share the data and compete only against the original threshold. This measures recovery of an isolated line approximately. It assumes the line is steady, the motion is correct and there is no reference leakage.

| Integrated power / channel scatter | 3.05 GHz inertial | 3.05 GHz compensated | 3.40 GHz inertial | 3.40 GHz compensated |
|---:|---:|---:|---:|---:|
| 0 | 0/48 | 0/48 | 0/48 | 0/48 |
| 0.50 | 6/48 | 2/48 | 2/48 | 2/48 |
| 0.75 | 25/48 | 20/48 | 19/48 | 18/48 |
| 1.00 | 42/48 | 39/48 | 44/48 | 42/48 |
| 1.50 | 48/48 | 46/48 | 48/48 | 48/48 |

The [two motions separate](detuning.csv) by an amount that changes by 124–138 kHz. Even allowing an arbitrary constant offset, only 44 or 35 of the 375 target spectra lie within ±6 Hz of a common frequency in the opposite frame, all on one date. The exact harmonic predictions never overlap the opposite ±100 kHz grid. The compensated model still shifts by about 2 kHz relative to a fixed receiver channel. See the [1,536 injections](injections.csv) and [summary](sensitivity.csv). These are relative sensitivities. The input data do not establish an absolute radiated-power limit.

## Instrument checks and reproduction

Two other [catalogued events in the same pointing](comb.md) confirmed the positive frequency step and the drift sign within one channel. They predicted structure in a different band, including in the reference directions. The original paper already attributed these events to interference. The [pointing metadata](protocol.md) still contain a declination discrepancy and an ambiguous telescope identifier. We used the named site and the star's catalogued direction for the model. We cannot independently verify the beam center or the absolute time to better than the file metadata.

Use the supplied [archive index](archive.csv) and [headers](headers.csv). From this directory run `python forecast.py`, `python replay.py`, `python search.py`, then `python replay.py --late`, `python search.py --late`, `python inject.py` and `python figures.py`. The replay script calls the original acquisition routine without the campaign deadline and checks extracted power hashes. Each split records selected coordinates, source hashes and hashes of the numerical arrays in the [early](early.json) and [late](late.json) records. Byte-level checks on the historical records require the original line endings. Archive server access uses HTTP range reads and cannot verify the whole file's checksum.
