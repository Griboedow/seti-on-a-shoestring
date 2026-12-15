# Could two radio carriers identify Earth as the addressee?

The [frequency separation and drifts](protocol.md) were testable in 3,648 scans of **1,997 stars**. Of [131 matches](central.csv), [23 pairs](survivors.csv) survived comparison scans, all towards two stars. [Shifted predictions](translations.csv) matched at least two stars in 928/1,024 trials.

![All 23 pairs fall on regular frequency grids](grids.png)

All 46 lines fit [1 kHz grids](comb.csv) within 2 Hz. This retrospective check found 192 extra lines at 612 neighbouring grid positions and zero after ±250 Hz shifts. Both bands have [known interference](https://science.nrao.edu/facilities/vlba/docs/manuals/obsvlba/rfi). HIP 73005 had [no repeat](repeats.csv). HIP 11915 had no second eligible scan.

[Recovery](injections.csv) was 3,370/3,477 for eligible pairs already catalogued at S/N 35, falling to 393 with a one-hour orbital timing error. [Geometry checks](geometry.json) show why proper motion and the full Doppler ratio matter.

After [reduction](../network/prepare.py), run `sky.py`, `screen.py`, `diagnose.py`, `inject.py`, `plot.py` and `python -m unittest`. [Counts](summary.json) · [Scan index](../network/scans.csv)

Derived from the Breakthrough Listen release by [Enriquez et al. (2017)](https://arxiv.org/abs/1709.03491) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected, paired and transformed catalogue hits. No raw spectra were opened.
