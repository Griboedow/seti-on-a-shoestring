# The same TESS signal twice, with an eclipsing neighbor

**A known duplicate led us to a specific star 12.1 arcsec away.** Gaia predicts two eclipses of TIC 452972463 per 6.471-day orbit. In 542 paired ZTF r exposures, both losses appear at that star. The central aperture changes by less than 0.005 mag in the same windows. This is a plausible ordinary source for the signal assigned to TOIs 3985.01 and 3987.01.

![The sky positions of the central aperture and the eclipsing neighbor. In red-band ground observations both predicted minima occur at the neighbor.](location.png)

The shaded windows were fixed from Gaia before opening the ground light curves. Horizontal segments give mean nightly residuals inside them. Points are individual r observations relative to each ZTF object's median magnitude. The chart shows two positions, not an image or the boundary of the TESS aperture.

[Survey plan](plan.md) · [Position check](positions.md) · [Ground prediction](localization.md) · [Four searches](../README.md)

## What was already known?

In July 2021 [ExoFOP retired TOI-3987.01 as a false alarm](https://exofop.ipac.caltech.edu/tess/edit_obsnotes.php?id=452972453). The [TOI-3985.01 note](https://exofop.ipac.caltech.edu/tess/edit_obsnotes.php?id=604863428) records the same signal, a report by Panahi, Mazeh and Zucker of an off-target dip in two Gaia observations, and a request for focused red-band observations to determine the source. The [neighbor list](https://exofop.ipac.caltech.edu/tess/download_nearbytarget.php?id=452972453&output=csv) assigns both targets to Gaia 424977122639511680. The duplicate on its own adds no evidence. We cannot identify the original two Gaia visits from that note.

Our comparison selected a different [Gaia DR4 eclipse model](nearby.csv), **424977122639659648**, identified as [TIC 452972463](https://exofop.ipac.caltech.edu/tess/target.php?id=452972463). Its proper motion is about 4 milliarcsec per year, negligible for separating these positions over the observations. Its period differs from twice the TOI-3987.01 period by 0.0091%. The TESS epoch falls 0.00372 Gaia cycle (35 minutes) from the predicted primary. This system has similar primary and secondary eclipses, so an apparent period close to half the orbital period is plausible. Gaia already classified the source. We do not claim first identification.

## Did the red-band test work?

Yes. We used the Gaia orbit directly in ZTF data from Palomar, with no change to the period or phase. We compared the same exposures at both positions, averaged measurements within a UTC date and subtracted a reference near the two quadratures. Positive values mean fainter. The r comparison used 46 control dates and g used 44.

| Band and eclipse | Dates in window | Central change (mag) | Neighbor change (mag) | Difference (mag) | After dropping largest difference (mag) |
|---|---:|---:|---:|---:|---:|
| r primary | 8 | +0.003 | +0.107 | +0.104 | +0.098 |
| r secondary | 7 | +0.004 | +0.104 | +0.100 | +0.093 |
| g primary | 9 | +0.004 | +0.125 | +0.121 | +0.107 |
| g secondary | 8 | −0.007 | +0.101 | +0.109 | +0.103 |

Both [time halves](positions.csv) favored the neighbor. The [central bins](profile.csv) were fainter than the average of the two outer bins at both minima. Some bins contain only one night. Only **3 of 1,189** supported [phase placements](shifts.csv), including the real one, matched or exceeded the weaker r contrast. In 335 paired g exposures it was 9 of 706. The shifts overlap and these ranks are descriptive.

In [128 injections per band](recover.csv), 74 r and 51 g placements had sufficient coverage. At 0.12 mag the differential rank and deletion check recovered 74 and 48 respectively. These tests hold the reference medians fixed and omit the extra timing-profile and central-amplitude checks. Real variability remains in the injections.

The original broad TESS aperture can include several stars. Another source lies 1.01″ from the central position. ZTF cannot cleanly separate that central pair. We resolve where a matching pair of eclipses occurs, without measuring how much of the original TESS flux it supplied. The old Gaia report, the DR4 model and our DR4 photometry can overlap in observations. Palomar supplies the separate instrument.

## Selection across the sky

We froze the [ExoFOP targets](targets.csv) on 27 December 2026. A TFOPWG false alarm (FA) is a different label from a false positive (FP). Only 23 FA entries also carried the original TESS instrumental or systematic label IS. Of those, 20 had a positive period. None had a nearby Gaia eclipse model in this test. The one FA match had originally been marked PC.

| ExoFOP group | Rows | Periodic | Model within 120″ | Pass period and uncertainty cuts | Match TESS epoch | After ¼-period shift |
|---|---:|---:|---:|---:|---:|---:|
| FA | 98 | 94 | 8 | 1 | 1 | 0 |
| FP comparison | 1,355 | 1,344 | 541 | 254 | 247 | 8 |

The FP matches cover 246 distinct stars. Only one match lies within 2″. One source can appear in more than one aperture, including both rows of the TOI-3985 field. We kept [every pair](pairs.csv). At [256 other offsets](rotations.csv), the FA count averaged 0.19 and sometimes reached one. The FP count averaged 47.9 and peaked at 248. Comparable secondary eclipses often match near half a cycle. These controls do not establish unusual behavior. ExoFOP sources have already undergone follow-up. Some ground identifications may have informed their labels.

## Could Gaia photometry recover a dip at the intended star?

**The strict test had almost no sensitivity.** We projected Gaia positions to J2000 as planned. Of the 94 periodic FAs, 84 had a [match within 2″](selection.csv) and only 16 had enough accurately timed visits and alternative phases. No IS case had adequate coverage. Catalog coordinate epochs matter. For example, the [ExoFOP target page](https://exofop.ipac.caltech.edu/tess/target.php?id=452972453) specifies epoch 2015.5. [Unpropagated positions](static.csv) yielded 91 matches, 82 with the same counterpart as the primary run. Only 15 were testable this way.

The best [primary rank](scores.csv), 0.0422, came from three cycles of TOI-3920.01. Its position is ambiguous. [ExoFOP already documents the duplicate TOI-6011.01](https://exofop.ipac.caltech.edu/tess/edit_obsnotes.php?id=2016376984) and earlier ground detections. No entry passed the threshold of 0.05/98. This rank requires at least 1,960 supported trials, possible for only five of the 16 primary comparisons. Identical sets of observations at adjacent trial phases also tie.

Across the 84 associations, **zero of 5,376** [injected phases](injected.csv) passed the strict gate, even for 5% dips. Just 871 placements had coverage. At an uncorrected 5% rank and with the sign checks, 70 at catalog depth and 586 at 5% passed. No exclusion follows. A denser time series would be needed. We do not relax the gate to nominate a candidate.

## Reproduce

Run these offline checks from this directory with the [repository environment](../../requirements.txt). They independently evaluate the catalog and timing comparisons, and use dense equal-night weights to verify the Palomar phase scans.

```sh
export OPENBLAS_NUM_THREADS=1
python verify.py
python check_ground.py
```

[Gaia eclipse extracts](models_sky.csv.gz), [host cones](hosts_sky.csv.gz), [Gaia epochs](epochs.csv.gz), [batch hashes](batches.csv), [ZTF photometry](ztf.csv.gz) and [requests](requests.csv) preserve the inputs. The ESA timeouts on large joins led us to query indexed sky intervals and apply exact separations locally. The ExoFOP download used for selection had SHA-256 `2f5ded32919209a69125a1b4d5602cf922211127c8837c22bd7312d81dbf3712`. A changed live list can fail the snapshot check. Use the fixed selection for a historical replay.

```sh
python retrieve.py                  # compare the current ExoFOP sample
python footprints.py                # optional regeneration, astropy-healpix 2.0.1
python direct.py hosts              # ESA host positions
python direct.py models             # ESA eclipse models
python point.py                     # ESA DataLink
python cones.py                     # IRSA ZTF
python neighborhood.py
python dips.py
python locate.py
python diagram.py
```

We used ExoFOP at Caltech/IPAC, ESA Gaia data processed by DPAC, and ZTF survey products served by NASA/IPAC IRSA. See the [earlier Kepler comparison](../../blind/clocks/findings.md) for a different rejection rule.
