# Two missing edge measurements

The [calibration](forecast.json) was frozen before evaluation. The initial evaluation stopped at its check for finite ratios. A scan for invalid entries found two NaNs, at 57.4 and 57.5 MHz in the 1 MBd, −31 dBm file. No other error values were printed and no policy was scored. The first-column grids alone had indicated complete coverage. This note records the response before scoring.

All frozen choices, including the other-rate and amplitude controls, are between 54.8 and 56.3 MHz. **Keep them exactly as selected** from the original calibration grid. Each has all three measurements. No bit error ratio will be imputed.

Restrict the two shared hindsight searches to complete three-point windows in all eight traces. They span centers 54.8 through 57.2 MHz. The full-range diagnostic uses each trace's own complete windows after dropping the first two rows and the invalid trailing pair where applicable. Recheck that restricting the calibration to the smaller common grid would not change the stored choices. Preserve the initial checks and selection code by hash. Use the corrected entry point in `evaluate.py` for the evaluation. The initial `score.py` remains the frozen design and supplies the same scoring functions.
