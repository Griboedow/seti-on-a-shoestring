# Can pulse shapes carry a recurring four-rotation rule?

**B0329+54 was bright in both frequency halves on three dates. None of four predictions transferred. B2111+46 had insufficient two-band sensitivity.** We tested energy and a shift of energy between the early and late sides of the pulse. Each was read either continuously or in groups of four rotations. We did not identify specific mode transitions in these short observations.

[CAMRAS](https://www.camras.nl/) [Dwingeloo public observations](https://data.camras.nl/pulsars/), CB+TJD and TJD, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [protocol](protocol.md) links the source studies. These are total-power measurements. For the electric field see [B1642−03](../pulsar_field/README.md).

## What the clock resolves

From each five-minute filterbank we recovered the wrapping sample counter in column zero and verified continuity. We used the file's frequency metadata and folding parameters for incoherent dedispersion. The analysis masks unstable or extreme channels, normalizes with the median and median absolute deviation, clips isolated outliers and folds into 1,024 bins. Longitude is measured relative to the start of **each recording**. We reacquire the gate in each visit. Absolute timing between dates is unconstrained. The archive identifies the telescope as Dwingeloo. The legacy SIGPROC sidecars also contain the labels `Effelsberg` and `FAKE`. We rely on the archive for provenance.

| Source and visit | Paired rotations | Peak at gate, low / high | High minus low peak time |
|---|---:|---:|---:|
| B0329+54, [19 Jan](A_folds.csv) | 419 | 176.9 / 65.6 | 0.0 ms |
| B0329+54, [6 Feb](B_folds.csv) | 419 | 364.9 / 17.2 | +0.7 ms |
| B0329+54, [28 Feb](C_folds.csv) | 419 | 68.3 / 36.2 | −2.8 ms |
| B2111+46, 19 Jan | 294 | 8.3 / 3.9 | Unreliable |
| B2111+46, 28 Jan | 294 | 6.9 / 0.4 | Unreliable |
| B2111+46, 28 Jan at 1.4 GHz | 295 | 1.6 / 3.2 | Diagnostic only |

Peak levels are in robust background scales after smoothing, without a trials correction. A threshold of five in each half is a data-quality cut. A peak difference includes profile evolution and residual dispersion. The first five recordings start at 441.4 MHz according to their headers. In the 1.4 GHz file even the smallest low-band median was 1,116 digital units, above the locked maximum of 500. The original filter rejected that visit. [A diagnostic rerun](last.py) divided its power codes by 64, preserving the frame counter, and still found insufficient contrast. Only B0329+54 supports the full test.

## Did the same restriction recur?

In each window of four rotations, sort the measured levels. The [76 candidate sets](../return_optical/signals.py) each allow 12 of 24 orders. If sampled uniformly, every such set has perfectly uniform three-position projections. A channel can therefore constrain the fourth rank without changing the order statistics of any three positions. Natural correlations can also change the fraction admitted.

Fit on [A](A_scores.csv) using the combined band, select one rule per measurement and clock, then fix it for [B](B_scores.csv) and [C](C_scores.csv). A framed decoder may reacquire one offset using the combined band. Both halves must then agree at that offset and beat the displaced gate. The table shows the weaker half in each visit for B0329+54. All values miss even the 65% requirement.

| Observable | Clock | A | B | C |
|---|---|---:|---:|---:|
| Energy | Every rotation | 46.2% | 47.4% | 47.8% |
| Energy | Every fourth | 44.2% | 44.2% | 51.0% |
| Late minus early | Every rotation | 49.0% | 50.2% | 51.4% |
| Late minus early | Every fourth | 48.1% | 56.7% | 56.7% |

In [controlled additions](sensitivity.csv) we ran all 76 rules against the same B0329+54 measurements. The coefficient multiplies the [dimensionless waveform](../return_optical/injections.py) and the standard deviation of each observed on-pulse series. It is not the resulting signal RMS. With coefficient one no pattern passed. At three, framed recovery was 76/76 for energy and 56/76 for contrast. At six it reached 76/76 for both, while the rolling rule recovered only 41/76 and 10/76. Adding the same pattern to the displaced gate led to zero passes. Switching to the complementary set on C still fooled the framed test in 2/76 and 1/76 cases. Reacquiring alignment allows false matches. These data say little about weak modulation or rare mode switches.

## Replay

Run `python verify.py` offline to recompute the folds' detection metrics, rule search and injections from tracked tables. Add `--raw` to verify downloaded file hashes. The local [discovery record](discovery.json) has no external timestamp. To rebuild with about 2 GB of downloads, use the commands below from this directory. The last visit requires the explicit gain diagnostic described above.

```sh
python fetch.py A
python order.py A
python fetch.py B C
python order.py B
python last.py
python inject.py
python verify.py --raw
```
