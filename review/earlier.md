# Moving infrared sources and small bodies

[Earlier work](../ARCHIVE.md) · [Archived radio leads](radio.md) · [Offline checks](check_earlier.py)

**2013 XY20 still warrants an astrometric check.** The discrepancy depends on the force model and the available observing nights. None of these archived leads supports a technological origin.

## What became of the apparent matches?

| Lead | Evidence and decision |
|---|---|
| [SIMP J013656.57+093347.3](../infrared/findings.md) | The W1 and W2 measurements predicted W3 to within 0.005 mag. In J, the object was **128 times brighter** than the same blackbody predicted. [JWST spectra](https://doi.org/10.3847/2041-8213/ad9eaf) support atmospheric variability. |
| [WISE J0521+1025](../infrared/motion_screen.csv) | The sole motion-catalog match with at least three usable bands relied entirely on WISE. Its historical J value was a limit. [Spectroscopy](https://arxiv.org/abs/1307.2722) identifies a T7.5 dwarf. With usable W3 and J, the 180–1,200 K model passed 0/45 local rows and 0/28 motion-catalog rows. The samples overlap. |
| [2006 RH120](../dynamics/findings.md) | A restoring acceleration reduced the fitted median error slightly but worsened three of four [omitted campaigns](../dynamics/rh120_fits.csv). The final median error grew from 10.83″ to 12.29″. The reference orbit used the full observation span. Among 38 bodies with semimajor axes within 0.05 au of 1 au, 19 had a restoring sign against 22.05 expected after matching magnitude and eccentricity groups. |
| [2013 XY20](../xy20/README.md) | Two March 2020 positions from station T12 missed the JPL orbit by 0.907″ and 0.960″. Using 77 earlier positions, the pair's RMS error fell from 0.930″ under steady acceleration to 0.092″ with smooth orbital phase dependence. Withholding station 291 as well raised the latter to 1.092″. These models were tried after seeing the anomaly. |

T12 observed [2020 FJ4](../xy20/clock_control.csv) twice between the XY20 integrations. A shared 29 s clock error would have displaced each FJ4 position by over 11″. Both were within 0.28″ of prediction. A problem confined to the XY20 exposures remains possible. The four [Mayall images](../xy20/measurements.csv) cover one night in 2014. The archive study had no independent observation after March 2020. The most useful evidence would be the original T12 frames and timing records or a new position tested against a forecast fixed before refitting.

## Where the archive ran out

For 21 moving sources without usable J, the [largest predicted W3 signal](../infrared/forced_w3.csv) was only 3.54 times the noise, measured at 0.65. This leaves their spectra unresolved. The [SPHEREx comparison](../spherex/protocol.md), [solar focal-line tracks](../lens/protocol.md) and [weak burst companions](../postcursors/protocol.md) stopped before completion. Their planned samples support neither a detection nor a prevalence limit.

Run `python review/check_earlier.py` from the repository root to recount selected diagnostics from the saved tables. No orbit or spectrum was refitted.
