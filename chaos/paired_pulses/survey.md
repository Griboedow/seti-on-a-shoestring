# Paired pulse amplitudes from two sites

[Dawson et al. (2022), sections 2 and 3.2](https://arxiv.org/pdf/2201.05763v1) observed PSR J0953+0755 simultaneously at Parkes and FAST on 2019-09-25. They estimated one amplitude per pulse with a separate template at each telescope and checked the alignment visually. Their bit comparison removed joint outliers exceeding three standard deviations. The plots preserve **3,900 pairs before that cut**, including all 56 rejected pairs. This makes it possible to test what each site can decide locally once the pulse indices agree.

[Kaur et al. (2025)](https://arxiv.org/pdf/2506.08056) discuss the same timing experiment. The repository's [Vela peak measurements](../isolated_peaks/README.md) and [B1937+21 echoes](../parallel_reference/README.md) use single observatories. Neither supplies two stations' simultaneous amplitude estimates.

## What is available

The [v1 source archive](https://arxiv.org/src/2201.05763v1) is a 2,048,121-byte gzip tar containing the editable vector figures. The [submission record](https://arxiv.org/abs/2201.05763v1) points to [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). We keep the original files and the complete digitization in ignored local storage. The repository contains extraction code and [aggregate consistency checks](audit.json).

The [Parkes PX500 archive](https://doi.org/10.25919/5da6f31a8ac95) has a matching PDFB4 observation in [part 1](https://data.csiro.au/dap/ws/v2/collections/41535/downloadfile?fileName=raw/t190925_020311.sf) and [part 2](https://data.csiro.au/dap/ws/v2/collections/41535/downloadfile?fileName=raw/t190925_020311_1.sf). Range reads of the two PSRFITS headers confirm the source, 1,369 MHz center, 2-bit samples every 64 µs and a continuation at subintegration 6,867. The first header specifies summed power over 512 channels spanning 256 MHz. The article reports 4,096 channels across 500 MHz centered at 1,250 MHz for FAST. We did not locate public FAST samples for this scan. The table comes entirely from the article.

## Reconstruction and independent checks

1. **Figure 2** in `compareParkesFAST.pdf` encodes a cross per pair. Its horizontal label is FAST and its rotated vertical label is Parkes. The ranges are 0 to 12 and −5 to 25 in arbitrary units. The editable paths give the marker centers in sequence. The visible page draws 39 groups in the same order with 100 markers reversed within each group. Restoring those groups reproduces all centers within 0.0023 PDF points.
2. **Precision.** The axis origin is (80.2568, 143.7129) points. Both coordinates fall within 0.0014 points of a 0.1-point grid relative to that origin. We snap to that grid to keep ties intact. One step represents 12/6,467 units at FAST and 30/4,535 at Parkes. Printed decimals encode the conversion, with no added measurement precision.
3. **Figure 4** in `compareMethods.pdf` plots normalized differences against pulse number. Each rejected cross maps unambiguously to an index by rounding, with maximum discrepancy 0.229 of a pulse. We count four cubic segments per accepted circle, including five repeated outlines that share a move command. The 3,844 circles in path order occupy the remaining indices. Their horizontal positions alone are too coarse to distinguish every neighbor.
4. **Order check.** Fit a quadratic predicting the Parkes coordinate from FAST solely to reproduce the paper's calibration. The signs of the resulting residuals agree with the separate time plot in 3,822 of 3,844 retained pairs and 56 of 56 excluded pairs. The 22 discrepancies remain in place. No flux or index was adjusted to improve this agreement. This checks rendering order within one observation. The fit and residuals never enter the exported amplitudes.

The figure does not recover absolute times, missing rotations outside the plotted sequence, uncertainties per pulse or electric-field phase. Both sites already share the authors' identification of the same pulses. The published rejection flag uses both stations and must be treated as shared information. Emission variability, scintillation, different bands, receiver noise and coarse digitization can all affect this comparison.

## Reproduce

Run from this directory with Python, NumPy and requests.

```sh
python extract.py --fetch
python verify_extract.py --require-cache
```

The first command downloads the pinned source only if absent. Subsequent runs can use `python extract.py` offline. The result is `scratch/pulses.csv` with columns `pulse` (0–3,899 in recovered order), `parkes`, `fast` and `paper_reject` (1 for an excluded pair). Without a cache, `python verify_extract.py` checks the recorded counts, geometry bounds and hashes only. With the cache it checks the table and replays extraction from both figures without a network call.
