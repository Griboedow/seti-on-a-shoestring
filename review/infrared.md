# Infrared leads, astrometry and an atmospheric claim

[Candidate review](README.md) · [LHS 1817 timeline](../LHS1817.md) · [Offline checks](check_infrared.py)

## What survives at LHS 1817?

**The infrared source changed. Its origin is open.** The binary is an exploratory lead. It had a neighbor 9.52″ away and lacked the required Gaia radial velocity. Among the [312 stars meeting the original cuts](../shortwave/hosts/findings.md), none passed both infrared tests. The other conspicuous dual outliers, HD 24916 B and HD 4378 A, have severe blending. HD 53143 has a known debris disk.

| Evidence | What the check establishes | What it cannot establish |
|---|---|---|
| [2010 WISE](../phase/wise.csv) | Refitting 13 and 14 distinct scans gives W2 semiamplitudes of 5.80% and 5.63%. The 12 usable March W3 scans give 11.47%. The variable W3 image peaks [near the binary](../shortwave/hosts/orbital_positions.csv). | The image and light curve reuse the same exposures. The period near 7.44 hours comes from spectroscopy. [Other periods fit the sampling](../phase/findings.md). |
| [Later W2 visits](../floor/findings.md) | The same 21 later visits give 4.24% and 4.64% lower mean flux relative to March and September. Leave-one-out calibration gave maximum declines of 3.03% and 3.19% among 250 controls per comparison. | These are two reference levels for one decline. Selecting the binary first prevents using its rank as a discovery probability. |
| [Orbital phase](../floor/matched.md) | The bright side lost 11.03 and 11.83 mJy more than the faint side. The [constant neighbor](../floor/leakage.md) could account for at most 4.10 and 4.12 mJy by positive leakage. | Only seven early scans per season enter these phase windows. A variable blend, poor profile fit or a drifting clock can escape the leakage bound. |
| [Other binaries](../magnetic/findings.md) | The ratio of early to later W2 semiamplitude was 7.01. The largest of 84 prespecified comparisons was 2.59. Only 21 met the additional 80% recovery criterion for a 5.6% wave. | AM Her shows a partial natural analogue. [Thermal models](../radiance/findings.md) can fit the strongest bands. Their geometry and energy source are uncertain. |
| [Optical timing](../epoch/findings.md) | An unused TESS sector peaked at phase 0.247 against 0.250 predicted for the double wave. The revised orbit removes the apparent early infrared maximum. | This validates the clock. [Camera direction](../heatfront/transfer/findings.md) and [cool patches](../heatfront/quadrature/coverage.md) affect the later optical data. Optical measurements missed the 2010 infrared visits by [over eight days](../redlight/findings.md). |
| [SPHEREx](../edge/findings.md) | The rise beyond 4.8 µm exceeded 85 comparison stars. None of [31 spectral controls](../sodium/findings.md) matched the rise in both releases. Adding that rise to their data recovered 17/31. | The wavelength split followed inspection of both releases. A wider aperture dropped DR1 below two of 76 controls. [Position](../displacement/findings.md) and [chemistry](../absorption/findings.md) remain uncertain. |

A fixed 582 K source at the old sky position predicted 4.39 mJy and left [0.11 mJy after correction](../binary/findings.md). This rules against that particular steady background model. A [dust ring](../ring/findings.md) can match colors, though the [complete rim](../rim/findings.md) fell short in amplitude. [Swift](../energy/findings.md) recorded five hard photons against 35.2 for a persistent hot shock. Its observations missed the 2010 state. [W1 saturation](../wings/findings.md) and a [weak W4 constraint](../radiance/findings.md) limit the temperature inference.

## Does radio provide independent confirmation?

The [six VLASS maps](../heatfront/radio/images.csv) represent **four dates**. They establish variability. With the published four-noise-scale and 10% calibration allowances, all three visits after 2017 admit one constant level between **1.515 and 2.133 mJy** (rounded). A first-visit flare above that level still works. A sinusoid with a fixed phase can also intersect the allowed ranges. The 3,991 compatible clock draws out of 3,996 measure feasibility, with freedom in amplitude and scan timing. They give no odds in favor of a wave.

The [12 pairs of 2027 windows](../radioclock/windows.csv) have yet to be observed. Under the [stated assumptions](../radioclock/findings.md), an upper bound on the 3 GHz rise below 4.48 mJy in 3 h 43 min would miss even the wider model. A rise would need replication on several orbits. Magnetically active binaries can flare and rotate. The more direct test of the original anomaly is **simultaneous unsaturated infrared photometry across a full orbit during a bright state**, repeated on another night.

## Other surviving measurements

| Source | Evidence retained | Main ambiguity and useful follow-up |
|---|---|---|
| [C48, Gaia DR4 2095551965773599360](../companions/findings.md) | A 129.77-day prediction reduced squared error by **50.61%** on [30 withheld visits](../companions/c48_validation.csv) in 18 interleaved groups. Scale 0.957. | A scan alias near 130.45 days and a failed chronological split weaken an orbital interpretation. Extra nuisance terms remove 61% of the projected power. The spectral forecast failed but **each** model recovered only 1/150 nominal injections with the correct sign. Independent velocities near 1 km/s over several months would be informative. |
| [HD 202410 B](../photosphere/findings.md) | A two-source fit still leaves **32.86%** excess at 12 µm. Five of 966 [field residuals](../photosphere/held_out.csv) were at least as large. | Ten exposures cover a single 0.86-day visit. Motion explains much of the [apparent fading](../secondary/motion.md). Closer optical matches put the 4.45–4.98 µm result ninth of 20 in both releases. A resolved 12 µm measurement after proper motion could separate co-moving dust from a background source. |
| [Gaia DR3 2981818948336660224](../lowmass/README.md) | The pair is bright near 5 µm and the centroid moves toward the target at longer wavelengths. | At 12 µm, 300/937 September blank positions reached the measured residual. Two reductions of September reuse the same data. The 6.1″ neighbor and an unresolved source near the target complicate attribution. |

## Other apparent matches

* **[K2-18 b](../atmospheres/findings.md).** A methane-bearing atmosphere fits the repeated broad feature. Pooling two later transits separately for each reduction gives DMS coefficients of +0.51 and −1.31 standard errors. At 9.7 µm the largest positive response across the reference reductions and bin shifts is below one standard error. These share a MIRI transit. The specific sulfur claim fails this check.
* **[V1043 Cen, C16 and the C19 comparison](../irchecks/findings.md).** V1043 Cen retained a correlation of 0.888 but scored 0.347 against 0.50 for the fixed relation. C16 missed the later fade. The lone field anticorrelation depended on calibration. [Switching levels](../switching/findings.md), [opposite eclipse colors](../reversal/findings.md), [phase asymmetry](../oneside/findings.md) and [W4 predictions](../difference/findings.md) gave no reliable recurrence.
* **[Mon-619 and Mon-1144](../reprocess/README.md).** Each had one two-band rise ≥2% among 56 dips in 17 stars. Both infrared bands faded in 49 events. [Hydrogen emission](../reprocess/spectra.md) at Mon-1144 missed the preselected criterion.
* **[Possible companions](../companions/findings.md#individual-checks).** C23 has a published orbit. C34's nearby entry is on the wrong side, C43 shows curvature and C36 has elevated astrometric residuals. The joint infrared displacement test failed. The proposed short orbit of HD 202410 A missed the measured velocity span. Background galaxies matter in the Hephaistos fields. No excess of companion indicators emerged across the sample.
* **Population checks.** [Wide binaries](../twins/findings.md) and [flybys](../encounters/findings.md) showed no paired excess. The [seven dim giants](../seismic/findings.md) missed the expected warm reradiation. [Cold shells](../heatfront/cold/findings.md) and [pulsar companions](../heatfront/spiders/findings.md) constrain specific models. The [reverse orbit search](../counterorbit/findings.md) stopped for low sensitivity. The [TRAPPIST-1 e spectral ordering](../limbpair/spectra.md) led in only one of six reductions.

## Recheck

Run `python review/check_infrared.py` from the root. It refits archived WISE scans, recalibrates the decline from individual comparison fits, reconstructs the phase contrast and checks selected spectral, imaging and astrometric results. Run `python radioclock/verify.py --full` for the separate linear programming check. The forecast assumes a persistent waveform and a finite set of clocks.

### Archive comparisons

We downloaded the two [2010 WISE fields](../phase/archive.csv) again. The raw responses differed in digest. The extracted [617 rows](../phase/wise.csv) across the target and five comparison stars were byte-identical to the published CSV. For the W2 decline, all [19 field and photometry queries](../floor/files.csv) returned the same row counts, totaling 92,201 rows. Raw response digests varied. Repeating the selection, visit fits and phase matching reproduced the nine checked tables within numerical tolerance, including 316 target scans and 5,536 fits across the field.

The six [VLASS input digests](../heatfront/radio/images.csv) matched the local FITS files. Remeasuring those maps reproduced all four tables of peaks, reference sources, orbital bounds and compatible clocks.

For an optional replay, prepare another checkout at this revision and point `copy` at its absolute path. Use the same [environment](../requirements.txt) for both. In that copy regenerate the tables, then run [the comparison](replay_lhs.py) from the original checkout. Start with a clean copy so that the local caches are empty. Downloads include six radio images totaling about 530 MB.

```sh
(cd "$copy/phase" && python -c 'from retrieve import CRYO, wise_query; import wise; [wise_query(t) for t in CRYO]; wise.extract()')
(cd "$copy/floor" && python retrieve.py && python measure.py && python match.py)
(cd "$copy/heatfront/radio" && python retrieve.py && python measure.py && python orbit.py)
python review/replay_lhs.py "$copy" phase
python review/replay_lhs.py "$copy" floor
python review/replay_lhs.py "$copy" heatfront/radio
```

Check that all reductions finished before comparing. The script compares table shapes, labels and values with relative and absolute tolerance of 10⁻¹⁰ for floating point numbers. This checks reproducibility on the same observations. It supplies no additional sky epochs.
