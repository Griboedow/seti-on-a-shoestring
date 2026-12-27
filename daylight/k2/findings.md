# A two-day K2 dip moves into the neighboring pixels

**No sustained dimming survived the two K2 reductions in 204 quiet stars.** One star accounted for every deep aperture loss. The strongest apparent dip reached 22.84% over a two-day window. Enlarging the aperture restored the light. The independent ZTF survey missed that interval, and a reverse search starting from its measurements found no qualifying two-night fade.

![Six-hour K2 light curves, signed pixel map and two measures of injected eclipse recovery](edge.png)

## Where the light went

The [K2-only search](plan.md) required at least 3% aperture loss at five robust scatter units. It produced 21 overlapping deep windows in EPIC 212464553. Six passed the persistence check, three each at two and three days. None retained even 40% of its depth in the pipeline-corrected light curve. No five-day window reached the initial threshold. The [brightening control](flow.csv) also produced zero survivors. The two reductions use the same photons.

In the strongest two-day box, starting at **BJD 2458193.25 TDB**, 13 of 198 other stars lost at least 2% in the aperture. The [median centroid](diagnostics.csv) moved 0.375 pixel relative to the surrounding six days. We [froze the empty primary list and follow-up tests](https://github.com/Griboedow/seti-on-a-shoestring/commit/06b7acb) before reading the [target pixels](https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c17/212400000/64000/ktwo212464553-c17_lpd-targ.fits.gz) or comparing the windows with Palomar.

| K2 measurement | Pixels | Median change in flux |
|---|---:|---:|
| Mission aperture reconstructed from pixels | 10 | −22.843% |
| One surrounding layer added | 29 | +0.276% |
| Two surrounding layers added | 55 | +0.063% |
| Pipeline-corrected light | — | +1.331% |

The [aperture test](apertures.csv) uses the median of six-hour bins relative to the fainter of the two three-day reference intervals. The [335 calibrated images](event.npz) reproduce the mission aperture flux within 0.004 electrons/s at every retained cadence. The [signed map](map.csv) uses means to allow direct addition, comparing the event to the equally weighted pre-event and post-event intervals. The original aperture lost 4,911 electrons/s. The outer pixels gained 4,870 electrons/s, accounting for **99.2%** of that loss. The largest gain and loss occur in adjacent pixels across the aperture boundary. The combined evidence favors motion across the mask.

[VSX 5160214](https://www.aavso.org/vsx/index.php?view=detail.top&oid=5160214) already identifies this star as a rotational variable spanning G 13.72–13.75. [VizieR](prior.csv) gives TIC 294320020 and Gaia DR3 3606801080053005184, classified SOLAR_LIKE. The nearest other Gaia source lies 15.42″ away using both Gaia positions, about 15.8″ from the earlier EPIC coordinates, and is 3.19 magnitudes fainter. We cannot exclude smaller intrinsic changes or unresolved light.

## Independent coverage

[Crossfield et al.](https://arxiv.org/abs/1806.03127) already cataloged C17 transits, binaries and variables. We excluded all [EPIC-like IDs](crossfield.csv) in their paper. This reanalysis uses the [prior overlap sample](../../isolated/kepler/methods.md) but searches for sustained deficits. The previous [half-hour test](../../isolated/kepler/findings.md) targeted a single exposure. [C19](https://arxiv.org/abs/2305.18516) offered too little reliable observing time for our controls.

Of 2,798 C17 targets, we used 207 cached and 391 additional [MAST products](archive.csv). Six consecutive HTTP 503 errors ended transfers. Higher projected ground coverage received priority. Among the 598 stars, nine lacked 160 usable bins. Of 205 meeting the quietness and coverage cuts, one was among nine literature matches, leaving 204. The [target table](targets.csv) records all cuts. Six-hour medians require at least six positive, quality-zero K2 measurements in each reduction.

Palomar supplied [2,653 valid detections](visit_flow.csv) from 3,366 projected visits. None covered any of the six [rejected boxes](rejected.csv). Of 180 shifted comparisons, 47 had coverage and zero matched. The reverse search tested every K2-covered box for at least 5% median ZTF loss and two nights each showing ≥5% loss at ≥3 noise units. None qualified.

| Duration | All starts | K2 covered | ≥1 ZTF visit | ≥2 nights | Stars with ≥2 nights | Strong 10% injections recovered |
|---|---:|---:|---:|---:|---:|---:|
| 2 d | 48,552 | 47,939 | 11,559 | 998 | 96 | 979 / 998 |
| 3 d | 47,736 | 47,126 | 16,547 | 1,920 | 103 | 1,871 / 1,920 |
| 5 d | 46,104 | 45,508 | 24,101 | 5,778 | 187 | 5,538 / 5,778 |

[Injections](recovery.csv) scaled both K2 reductions and coincident ground fluxes in each fixed box, preserving sampling, errors, baselines and peer masks. At 10% depth, 95.3–95.5% passed the provisional test where ground data existed. With two nights present, 95.8–98.1% passed the stronger rule. Across **all** starts only 2.0%, 3.9% and 12.0% respectively passed that rule. At 5% depth even conditional two-night recovery was under 44%. Overlapping starts share data. These tests use flat losses at known times and do not simulate pipeline suppression, selection of the winning window or irregular ingress. The null cannot establish a population rate.

## Reproduction

From the repository root, run `python -Werror daylight/k2/verify.py` with the [project dependencies](../../requirements.txt). It checks the [binned series](bins.npz), both search signs, ZTF time matches, shifted controls, injections and image sums offline. The K2 grid starts at BKJD 3346.5 (BJD TDB minus 2454833). Each bin stores the accepted cadence count, two normalized flux medians and two centroid offsets. [The earlier study](../../isolated/kepler/methods.md) supplies DR24 source baselines, visit times and flags. Rebuilding the bins and catalog context requires archive access.

```sh
cd daylight/k2
export OPENBLAS_NUM_THREADS=1
python acquire.py
python prepare.py
python search.py
python check.py
python pixels.py
python prior.py
python plot.py
python verify.py
```

Data come from NASA K2 via MAST, [ZTF DR24](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf) at NASA/IPAC IRSA, ESA Gaia processed by DPAC, AAVSO VSX and CDS VizieR. See the [plan](plan.md) for prior searches, aliases, data-quality rules and the exploratory controls.
