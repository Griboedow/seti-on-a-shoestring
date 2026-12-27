# Five ways a signal could escape a search

**27 December 2026. No new unexplained signal passed.** The most instructive case was a real period in the wrong place. An independent Gaia eclipse model pointed to a known neighboring binary. One star really did appear to fade, but the predicted infrared gain was absent. The other tests show how selection and modeling affect what an archive can tell us.

[Project](../README.md) · [Results by question](../RESULTS.md) · [Prior work](../SKIPPED.md)

## Two checks across telescopes

| What could we be missing? | Prediction and independent check | Outcome |
|---|---|---|
| [Real periodic events among rejected Kepler signals](clocks/findings.md) | Fix 129 Kepler clocks. Look for an eclipse nearby in Gaia. Test the 13 deepest targets in the selected magnitude range with ZTF. | Gaia matched KOI 4182.01 at a 23.47″ offset. The [existing Kepler matches](https://github.com/JeffLCoughlin/EphemMatch/blob/9178ff30c5916d3459c63a222abf6f6f42cd713b/AllMatchesSorted.txt#L393-L412) already link this field. Only five ground tests had sufficient support, all at cataloged binaries. |
| [Starlight redirected into warm emission](balance/findings.md) | Use the optical loss in ZTF to predict both NEOWISE gains for a gray absorber reradiating at 800 K. | One of 27 stars, C40, faded in g and r on two ZTF detectors. Its expected W2 rise of 0.970 mJy contrasts with a measured change of −0.035 ± 0.016 mJy. |

## Three ways to test the measurement itself

| Question | What was held separate? | Outcome |
|---|---|---|
| [Could merging WISE observations conceal a repeat?](merge/findings.md) | Predict the phase of a second visit at 4.6 µm from a first at 12 µm, then check AllWISE flags. Both visits used the same spacecraft. | All three once-per-orbit repeats met the flag threshold. Only four of 19 low-flag targets could be tested in both visits. Catalog completeness remains open. |
| [Could extra light conceal part of a transit?](lines/findings.md) | Predict dilution of Ni and Ti lines on one night from Fe lines on another with ESPRESSO at the VLT. | No transfer at the specified rotation speed. In simulations, fitting a star rotating at 3.05 km/s with 3.50 km/s created false agreement in 84.3% of trials. |
| [Can a moving debris ring cast a detectable shadow on a galaxy?](shadow/findings.md) | Fix the radius from ALMA, then reserve different pixels and dates in six Hubble epochs of HD 107146. | The apparent loss changed sign. The full rule recovered only 40 of 720 favorable 25% injections. No useful upper limit. |

## What would change the conclusions?

For the galaxy, observations with a different diffraction pattern and a stronger baseline would have to recover mock shadows first. The spectral test needs an independent constraint on the stellar surface velocity before a small positive transfer is persuasive. The WISE selection question needs many more low-flag stars with useful coverage in both visits. None of these limitations by itself supplies a lead.

Each study records the [prior-work check](../AGENTS.md), prediction and stopping rule. We committed the five plans before inspecting the respective validation measurements. These are archival reanalyses. Known objects, published classifications and reused data are identified in the reports. Injections estimate performance under stated assumptions.

## Reproduce the checks

After installing the [project dependencies](../requirements.txt), run the offline verifiers from the repository root. Each linked report gives the archive queries and full rebuild steps.

```sh
export OPENBLAS_NUM_THREADS=1
for study in clocks balance merge lines shadow
do
    python "blind/$study/verify.py" || exit 1
done
```
