# Which single dips disappear from a catalog search?

**A color-count cut missed 17 of 111 deep, three-band dips with at least seven G measurements rejected from the mean.** Gaia can record less light in both colors without flagging an outlier in each color. This establishes a selection effect. An object needs a separate check before we can say what caused the loss.

![The 144 three-band losses and Gaia depths at five predicted TESS positions](single.png)

## Start with the visits

We read 276,940,564 [Gaia DR4 rows](files.csv) for 8,716,903 sources in four regions. We excluded 152 file endpoints and the 1,224 members of the [independently selected cohort](../gaia/findings.md) present in these files. Of the remainder, 522,859 stars had at least 25 good visits and met the flux and scatter cuts. They contributed 43,811,089 visits.

| One event above threshold in a star | Loss | Gain |
|---|---:|---:|
| G changed by ≥10% and ≥8 robust scatters | 53,682 | 24,624 |
| Both colors supported the same visit | 144 | 407 |
| Seven or more AF measurements rejected from the G mean | 111 | 80 |

[Selection rules](plan.md) · [Measured events](events.csv.gz) · [Retained visits](visits.csv.gz) · [Catalog entries](catalog.csv.gz) · [Count test](selection.csv)

Ten of the 111 had zero BP outliers, nine had zero RP outliers and two had neither. Even among the 29 with G = 10–14.5 and at least 200 accepted G measurements, six fail the count test. These are aggregate counts. Passing can depend on an outlier at an unrelated time.

Twenty of the 144 already carry the Gaia [eclipsing binary classification](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html). One example, **2253501655824335232**, has G = 13.34, a 22.6% loss in G, 22.7% in BP and 22.3% in RP, yet zero RP outliers. We stop at the existing ECL classification. One observed dip does not imply a lack of periodicity.

A random visit in each quiet star received a simulated change in all three bands. We reran the selection with the original missing values and flags. The three-band test recovered 330,170 of 522,859 inserted 20% losses (63.1%), 352,118 at 50%, and 363,767 mirrored 20% gains. Two unmodified visits passed the loss rule at the sampled times. These counts precede the rejection-bit requirement. Other outliers, noise and absent colors can prevent selection even for large losses.

## Check the detector sequence

Of [17 dips projected onto TESS](coverage.csv) in sectors 1–19, [five](ranked.csv) pass the Gaia classification and image-quality cuts. Four have [another catalog source](nearby.csv) within 21 arcseconds in these regions. The additional [sector 20 check](../january/findings.md) keeps the original sample intact.

![Individual Gaia detections and comparison stars within fifteen seconds](detectors.png)

| Gaia DR4 | G loss | Usable AF samples | Weakest loss after margins in best seven | Quiet references within 15 s |
|---|---:|---:|---:|---:|
| 5480795641735600896 | 10.2% | 8 | Interrupted | 112 |
| 5481831003731432704 | 23.4% | 9 | 21.9% | 16 |
| 2251955536316460160 | 23.2% | 9 | 20.9% | 131 |
| 5480059965377428096 | 21.5% | 9 | 17.4% | 76 |
| 1646031170922504832 | 28.8% | 0 | All prefiltered | 36 |

The first star is the only count miss among these five. [Two other count misses](../baseline/findings.md) on silicon were already marked variable. AF4 is flagged and AF3 lost only 3.5%. The last star has additional flags on every sample. The middle three each stay dim across nine successive detectors, spanning about 39 seconds. All 27 carry bit 7. A strict veto on that bit removes every run. On the other visits of these five stars, 308 of 351 supported a clean seven-detector sequence. None passed the loss test without injection. At the observed depths 307 passed after injection.

No second star met the 5% and five-scatter **loss** threshold in any of the five ±15 s samples. There was one large **gain** in the field of 5481831003731432704. Source 5481832206324035072 gained 31.6% about 1.86 s earlier, 1,167 reference-pixel units away across scan. The gain was about 3,520 electrons per second against a target loss of 4,975. This coincidence warrants caution. Neither the 15 s nor the 60 s fields pass the shared-loss threshold. The field search covers a single row group at each position. The detectors share pointing, source assignments and calibrations.

[Prediction](detectors.md) · [CCD series](series.csv.gz) · [Run scores](detector.csv) · [Field summaries](field.csv) · [Other stars](simultaneous.csv) · [Reference visits](references.csv.gz)

The [additional Gaia error term](methods.md) reduces the three run margins to 21.8%, 20.8% and 17.3%. The same three sequences survive. Subsequent [position and name checks](names.csv) match the DR3 ID for every target. No VSX entry appeared within 35″. The [literature checks](../repeat/findings.md) show how easily a catalog search can miss prior work.

## Did another telescope see the same thing?

**No isolated exposure met the original test.** Only two of the five predicted exposures had a valid center and enough clean data for three hours of local comparisons. The first target has a central quality mask of 128. The second and fifth lack a sufficient baseline. On the other two, the weaker scores against both flanks were −0.03 and +0.57. None of seven usable one-day controls passed. Adding the expected loss for a full half hour gave zero of two recoveries at the selected times and five of seven at the controls. Our [duration estimates](duration.csv) show why a loss lasting only a few seconds is hard to test.

[Frame prediction](frames.md) · [Cutouts](frames.npz) · [Exposure log](images.csv) · [Short-window results](scores.csv)

**Three prolonged losses coincide with Gaia.** After seeing the short profiles, we [fixed a second test](hours.md) using data 10–20 hours away on both sides. We used the original exposures, including the [January extension](../january/findings.md), without moving any center. This is exploratory. The difference between the two results is the length of the baseline.

![Three dim scans fall within broad TESS minima. Difference images at right mark the target and its neighbor.](matches.png)

| TIC | Sector | Predicted loss in e⁻/s | Measured | Weaker score | Offset, pixels | Usable control dates |
|---|---:|---:|---:|---:|---:|---:|
| 229944268 | 19 | 23.29 | 22.23 | 7.10 | 0.096 | 10 |
| 375033106 | 7 | 7.63 | 7.71 | 6.24 | 0.078 | 8 |
| 256299188 | 20 | 94.72 | 104.79 | 25.98 | 0.053 | 11 |
| 150322222 | 2 | — | Insufficient data | — | — | 9 |

Both reductions see the three losses and at least one adjacent exposure at each position. None of 24 field apertures passes the shared-loss screen. For TIC 150322222 the central exposure exists, but there are 19 clean frames on one side and only one on the other. The [repeat test](../repeat/findings.md) can test its timing elsewhere.

None of 38 usable even-day controls passed. Among the 29 belonging to the three measured positions, injected losses lasting 40 or 300 seconds reached the two-reduction threshold zero times. Losses lasting 1,800 seconds reached it 22 times. These injections test single-frame sensitivity. They do not model an entire eclipse. The controls share sector data and baselines.

[Longer windows](hours.csv) · [Time profiles](profiles.csv) · [Image sequences](hours.npz) · [Difference frames](difference.npz) · [Independent replay](independent.py)

## Could a nearby star be responsible?

We [compared resolved Gaia visits](blends.md) to TESS differences accumulated across six exposures. The observations of each pair differ by less than 0.2 s.

* TIC 229944271, 7.0″ from TIC 229944268, lost 0.30%. Even its total estimated flux of 17 e⁻/s is below the measured deficit. In the sky-only reduction the position alone is ambiguous.
* TIC 375033107, 13.1″ from TIC 375033106, brightened by 0.03% while the target lost 21.5%. The difference center is 0.11 pixel from the target and about 0.59 from this similarly bright neighbor.
* TIC 1551647660, 13.0″ from TIC 256299188, brightened by 1.4%. Its estimated flux is less than 4 e⁻/s.

These checks disfavor the specified neighbors. Unresolved companions, color errors and correlated photometry remain possible. The [repeat tests](../repeat/findings.md) and [ground-based predictions](../ground/findings.md) favor ordinary eclipses. Finding the same drop with two telescopes establishes a useful astronomical signal without identifying its cause.

[Neighbor list](tic.csv) · [Positions](positions.csv) · [Measured and injected centers](blends.csv) · [Reproduction and credits](methods.md) · [Overview](../README.md)
