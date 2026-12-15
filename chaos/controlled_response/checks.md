# Reading the measurements

## Real-time traces and reconstructed traces

The [primary scores](B_scores.csv) use the measured input and output traces separately. In the 8 dB condition each of five reserved currents supplied 100 real-time cycles. At the nominal gate, output crossings numbered 98, 92, 84, 49 and 43 as the current rose. The immediate counts were 0, 0, 0, 26 and 34. This is consistent with the authors' reported change in latency with current. Absolute timing inherits the setup offsets of the authors' Fig. 7 analysis, also applied to the separate Fig. 6 acquisition.

The level reader compares the output 200 and 350 ps after the nominal input. In the real-time acquisition its accuracy fell from 71% at 49.4 mA to 46% at 51.0 mA. None of the currents cleared all fixed-reader criteria. A delayed, scaled copy of the input evaluated by the same rule gave 45.9%. An immediate output threshold gave 61.8%. Recalibrating at each current on a separate reconstructed dataset gave 62.6%, below the direct input's 70.6%. These comparisons do not give equal sensitivity to all conceivable linear or adaptive receivers.

The [timing checks](transfer.csv) shifted all sampling times without retuning thresholds. In real time the trigger rate ranged from 94.0% at −50 ps to 35.6% at +50 ps. The two-level score ranged from 68.6% to 42.3%. In reconstructed traces a −25 ps displacement gave 100% accuracy. Real-time accuracy at this displacement was 64.0%. The reconstructed traces were recorded on another day and aggregate repeated pulses. Their difference from real-time data cannot be assigned uniquely to averaging.

Each 8 dB trigger control includes one matched weak-illumination comparison at 20 dB. The empty controls use two times per cycle at three levels, giving 5 × 3 × 100 × 2 = 3,000 windows. They measure background between pulses. They cannot exclude clock-synchronous pickup or replace randomized omissions.

## Detuning

The [third acquisition](B_light.csv) used different wavelength settings and 200 consecutive periods each. In the reference run around 1547.07 nm the detector fired 200 times at each gain current. Around 1549.33 nm it fired 52, 69, 132, 194 and 200 times. The stronger monitor signal coupled with a reduction of at least ten percentage points repeated at the three lowest currents. The result weighs against an amplitude-only explanation. Wavelength-dependent illumination, optical filtering and detector response could also change the measured output. The broad peak window here differs from the primary fixed gate.

## Reproduction and licensing

The [original data](https://data.4tu.nl/datasets/30caa1da-2cc3-4f61-b1da-6b8efce8bed2) belong to Lukas Puts, Daan Lenstra, Kevin Williams and Weiming Yao. The baseline-subtracted gate arrays, peak reductions and plot from these measurements are adaptations under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). See [source notes](sources.md) for the modifications and original article.

Run these commands within this directory using Python with NumPy, pandas, requests and SciPy. Matplotlib is only needed for the plot.

* `python verify.py` checks the local locks and compact reductions offline. It recomputes all metrics and independently checks the level decisions and crossing counts.
* To rebuild the cache, run `python audit.py --fetch`, then `python archive.py A`, `python score.py A`, `python archive.py B` and `python score.py B`. For the supplementary experiment run `python wavelength.py A` and `python wavelength.py B`. The scripts request selected byte ranges. Existing pinned products are compared on replay.
* `python verify.py --cache` additionally checks the archived member digests, regenerates all voltage windows from cached measurements and repeats the [file inventory](source_audit.json). `python figure.py` renders the plot.

The gate arrays are indexed by run, cycle, port, clock shift and gate, in mV. Axis values are in [archive.py](archive.py). The light arrays store 16 measured wavelengths or three 200-element peak series for input, output and empty time. Gate data are synchronized by nominal clock phase only. SHA-256 text digests normalize CRLF to LF. A represents development at 49.0 mA and B the remaining currents. Locks document the local order, without an external timestamp.

