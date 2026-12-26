# Radio studies and replay

**No proposed signal passed its full test.** A strong circular-polarization ripple failed across a frequency gap. Its [changing background](splitter/background.md) differs from the stellar pulse by about −217 rad/m² in Faraday rotation, consistent with foreground or instrumental contamination.

These are distinct predictions on partly shared observations. Each directory gives the initial plan, limitations and sensitivity checks.

| Archive or target | Tests |
|---|---|
| J1839−0756 | [Opposite poles](poles/findings.md) · [Fixed path difference](splitter/findings.md) |
| NANOGrav | [Changing delays](bands/findings.md) · [Orbital shadows](shadow/findings.md) · [Plasma focusing](lens/findings.md) · [Reflected pulses](reflector/findings.md) |
| MeerKAT and Lovell | [Rotation of polarization](winding/findings.md) |
| Sydney Radio Star Catalogue | [Threefold sweep](thirds/findings.md) · [Position and polarization](photocenter/findings.md) |
| WX Serpentis | [SiO harmonics](multiples/findings.md) · [Frequency inversion in water masers](conjugate/findings.md) |
| ATLASGAL | [Methanol sidebands](sidebands/findings.md) |

Use the [repository environment](../requirements.txt). From this directory run `python replay.py conjugate` for one small study or `python replay.py` for all twelve. The [runner](replay.py) stages code in a temporary directory, reuses only raw archive files and compares regenerated products with the working copy. It downloads missing inputs into the ignored cache. The full run uses 23 source files totaling 1.16 GB. It needs Poppler's `pdftocairo` for ATLASGAL and a C++17 `g++` compiler for the polarization search.

A full replay from cached source files ran 67 steps and matched all 104 products byte for byte on Debian 13 with Python 3.12.14, Poppler 25.03.0 and GCC 14.2.0. Library and font versions can affect exact bytes.
