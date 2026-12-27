# Known eclipses in ZTF exposures rejected for poor image quality

**Flagged ZTF data still carry the eclipse signal.** During primary eclipses predicted by TESS, deep dips were nearly eight times as common as at two control phases. Away from the eclipses, flagged measurements also dipped about eight times as often as clean ones. A lone flagged dip remains unreliable.

![Dips peak near both TESS eclipse phases in clean and flagged ZTF data. The primary eclipse contrast is positive for 62 of 72 binaries.](flags.png)

## What passed

The [ZTF DR24 guide](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf) warns about clouds and moonlight. [El-Badry et al.](https://arxiv.org/abs/2208.05488) dropped exposures with bit 15 set when looking for binaries. This [planned reanalysis](plan.md) isolates detections with only that bit set (catflags 32768). A dip means at least 10% below the object's median clean flux in the same filter.

[Oddo et al.](https://doi.org/10.3847/1538-4357/ae0c0f) identified the M-dwarf eclipses using TESS. We used their [corrected positions](https://doi.org/10.3847/1538-4357/ae82f4) and kept their clocks fixed. The telescopes can observe different cycles years apart. These are known binaries. There is no new candidate here.

Of [89 selected binaries](sample.csv), [80 yielded usable ground data](coverage.csv). Two searches returned no detections and seven more failed our cuts. Of 178,677 retained measurements, 18,207 had only the image quality flag.

| [Phase comparison](summary.csv) | Binaries | Dips in eclipse | Dips in controls | Mean difference in percentage points |
| --- | ---: | ---: | ---: | ---: |
| Flagged, primary | 72 | 413 / 673 | 103 / 1,339 | +58.8 |
| Flagged, secondary | 73 | 376 / 717 | 97 / 1,324 | +46.0 |
| Clean, primary | 80 | 4,202 / 6,491 | 112 / 12,899 | +67.5 |
| Clean, secondary | 80 | 2,941 / 6,749 | 108 / 12,508 | +51.4 |

Each row requires eclipse and control coverage. We average differences over binaries, giving each equal weight. On flagged primary comparisons, [62 of 72 binaries](stars.csv) favored the predicted phase. Removing any one left at least +58.3 points. Both filters agreed (+58.5 in g and +59.7 in r). None of 4,095 [random shifts](decision.csv) reached the observed value. The 99th percentile was +8.7 points.

More than one published duration from either eclipse center, 1,027 of 12,314 flagged measurements dipped (8.34%), versus 1,115 of 108,124 clean measurements (1.03%). Timing drift and starspots can contribute. Other flag combinations supported only four primary comparisons.

## Did nearby stars dip too?

We selected the [first 12 eligible binaries by TIC number](field_selection.csv) and took the flagged exposure nearest primary eclipse center regardless of brightness. Ten had at least three [comparison stars](neighbors.csv) on the same exposure and detector quadrant. Dividing by the field median left [seven of ten](fields.csv) with dips. TIC 9707114 stayed 46% below baseline while its seven neighbors had a median brightening of 3%.

We used stars 10–90 arcsec away with at least ten clean visits in the same filter within 361 days. After archive timeouts we required ten catalog detections up front in two fields. This only affects the local check.

## How to check it

* We used 2 arcsec cones, 13–21 mag, positive uncertainty ≤0.10 mag, median separation ≤1.2 arcsec and ≥30 clean detections per [object ID](objects.csv). We converted mid-exposure dates to barycentric TDB at Palomar.
* We compared the central half of each eclipse with equal windows shifted ±0.25 orbital cycles. Phase rotations per target used an 8,192-point grid with coverage in both eclipse and control windows. Shared observing nights can correlate errors.
* We [injected losses](recovery.csv) across the entire sample at rotated phases. With no added loss, 8 of 512 trials passed. At 5%, 390 passed. All 512 passed at each of 10%, 20% and 40%. Injections keep actual variability, detections and flags fixed.

From the repository root, replay the compact measurements and [independent checks](verify.py) offline.

```sh
python secondlook/flags/measure.py
python secondlook/flags/verify.py
python secondlook/flags/plot.py
```

For a full rebuild run these commands first. The [target manifest](inputs.csv) and [field manifest](field_inputs.csv) pin response hashes. Future archive releases may change them.

```sh
python secondlook/flags/acquire.py
python secondlook/flags/prepare.py
python secondlook/flags/acquire.py --fields
python secondlook/flags/fields.py
```

## Data credits

TESS ephemerides and corrected identifiers are from Oddo, Dragomir, Powell, Kostov & Han (2026), linked above. ZTF data products are from [IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html), described by [Masci et al.](https://doi.org/10.1088/1538-3873/aae8ac).

Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility project. ZTF is supported by the National Science Foundation under Grants No. AST-1440341 and AST-2034437 and a collaboration including current partners Caltech, IPAC, the Oskar Klein Center at Stockholm University, the University of Maryland, University of California, Berkeley, the University of Wisconsin at Milwaukee, University of Warwick, Ruhr University, Cornell University, Northwestern University and Drexel University. Operations are conducted by COO, IPAC, and UW.
