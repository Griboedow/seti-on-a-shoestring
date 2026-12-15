# Three optical clocks tested at two other observatories

**None of the three patterns survived a change of instrument.** The most promising one in HARPS, a 39.31079 GHz spacing in spectra shifted with LHS 1140 c, gave a negative blue response over 101 ESPRESSO nights. L 98-59 b also failed on 66 nights. At the third star, K2-18, 63 CARMENES nights gave almost no response in the blue. A regular optical spectrum inserted at each exact predicted setting was measurable in all three series.

![Three trajectories from the last HARPS spectra to each independent instrument, with recovery of known artificial spectra at four strengths](comparison.png)

## What was predicted

The [HARPS analysis](../teeth/findings.md) searched for repeating spacings of weak lines in two colours, accounting for an orbiting source's velocity. A stable emitter should preserve both the spacing and the offset of every line in its rest frame. The first search had no passing result. We took its three best later rankings as leads and [published them](https://github.com/Griboedow/seti-on-a-shoestring/blob/087974a/prism/predictions.csv) before opening ESPRESSO spectra. The [first plan](protocol.md) recorded that K2-18 had no matching public ESPRESSO spectrum. We subsequently [specified a separate comparison](https://github.com/Griboedow/seti-on-a-shoestring/blob/ee3d784/prism/carmenes.md) at Calar Alto.

| Planet | Follow-up instrument | Nights | Blue | Red | Upper rank by delay | Upper rank by velocity | Adjusted ×3 |
|---|---|---:|---:|---:|---:|---:|---:|
| LHS 1140 c | ESPRESSO | 101 | −0.176 | +0.106 | 0.326 | 0.336 | 1.000 |
| K2-18 b | CARMENES | 63 | +0.080 | +1.178 | 0.215 | 0.205 | 0.646 |
| L 98-59 b | ESPRESSO | 66 | −0.031 | −1.598 | 0.894 | 0.905 | 1.000 |

The decision requires positive components in both colours at the original phase. We compare their minimum to 60,294 delays and to 19,999 shuffled velocity assignments. Each test uses the larger rank fraction times three, capped at one, and must beat three control velocity curves. The CARMENES test retains the same factor as a separate follow-up. Neither a rank nor a plotted response estimates the probability of technology.

* **LHS 1140 c.** The fixed stellar frame scored +0.138 against −0.176 in the planet frame. Across the two diagnostic halves the respective weaker projections in the planet frame were −0.806 and +0.364. Omitting any single night, with the template and normalization held fixed, changed the full score to between −0.432 and +0.017.
* **L 98-59 b.** The red projection was negative in both halves. Removing any one night left the score below −1.37. The reversed and observatory velocity curves both scored higher than the planet.
* **K2-18 b.** The [separate time and wavelength checks](registration.md) identified two discrepant velocity corrections in the selected FITS headers. After correction the star's spectrum matches HARPS in four independent intervals. The [two-colour prediction](k218.md) failed even with those corrections.

[ESPRESSO results](checked.csv) · [Nightly contributions](nightly.csv) · [Artificial spectra](injections.csv) · [CARMENES results](carmenes_checked.csv)

## How sensitive was this test?

We inserted a single periodic spectrum with precisely the forecast spacing, offset and motion, before the stellar template and noise fit. At an unsmeared peak of **0.01%** of the local stellar continuum per line, none of the three passed. At **0.03%** all three passed, with adjusted ranks 0.00134 for LHS 1140 c, 0.0477 for K2-18 b and 0.0146 for L 98-59 b. All 21 stronger examples passed. The signal contributes at thousands of line positions. These are three fixed patterns on measured backgrounds. The result gives no 95% upper limit or general sensitivity for finding an unknown pattern. See the [blind recovery study](../teeth/recovery.md).

A source would have to remain stable over the particular nights and be visible over a large part of each band. We have no reason to expect every optical technology to do this. Even the real planets' velocities are approximate under these circular laws. A change of telescope is valuable because [an actual laser](../teeth/leakage.csv) left a periodic imprint in the stellar channel of a commissioning instrument.

## Verification and reproduction

The [ESO Phase 3 release](https://www.eso.org/rm/api/v1/public/releaseDescriptions/176) supplies calibrated spectra with vacuum wavelengths corrected to the barycentre. We used the primary FLUX vector and converted WAVE to the common air grid. The maximum difference from the pipeline WAVE_AIR convention was 4.47 m/s. All 167 [selected files](selection.csv) were individual exposures. Their [programme identifiers, public URLs and SHA-256 hashes](manifest.csv) cover 7.41 GB of data from the VLT at Paranal. [Lillo-Box et al.](https://www.aanda.org/articles/aa/pdf/2020/10/aa38922-20.pdf) describe the LHS 1140 measurements and a fibre intervention.

As a sign check, [stellar line similarity](frame_checks.csv) peaked with zero added correction in both stars. Atmospheric oxygen aligned best at 1.00 and 0.94 times the observatory velocity. For L 98-59 the Earth's velocity spans only 12.7 km/s and the similarity at 1.00 is 0.792 against 0.795 at the peak. These checks did not change any orbital speed or spectral phase.

Run here after preparing the [HARPS inputs](../doppler/findings.md) and [initial search](../teeth/findings.md). The [CARMENES steps](k218.md) run separately. The last command checks the released nightly sums, individual omissions, injection outcomes and the five-digit grid indices against the frozen predictions without downloading spectra.

~~~sh
python catalogue.py
python retrieve.py
python confirm.py
python summary.py
~~~
