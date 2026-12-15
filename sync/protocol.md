# Frozen experiment | Two independent astronomical clocks for the same star

## Scope and blinding

This design and [forecast.csv](forecast.csv) precede access to any test light curves. Only Swift burst metadata, Gaia astrometry, TESS aiming lists, observing dates and a list of previously studied stars have been used. No TESS flux, candidate time, alerted object or published flare list was used to select the visits. Exclude all TIC identifiers and alternates from this project's earlier stellar echo target list. Stages A and B have disjoint target-sector pairs. Freeze A peaks and all conditional B times in a second public checkpoint before accessing B photometry.

The physical question is whether a nearby system might send a short optical pulse promptly on seeing a conspicuous, distant gamma-ray burst. Earth and a station within 100 pc see nearly parallel rays from a cosmological source. The direct burst is used only as a clock. The search concerns light from other stellar systems. The most distinctive prediction is that an error in the distance of **one star** must displace its response to **two unrelated bursts** by the same fraction of each geometric delay.

This adapts the [SETI ellipsoid](https://arxiv.org/abs/2206.04092) and [the SN 1987A TESS experiment](https://arxiv.org/abs/2402.11037). The trigger ensemble, common-parallax test across independent clocks, observation-level controls and calibration of a specific short-pulse detector are the new tests here. There is no assumption that responding to gamma rays is commonplace. A delayed, faint, intermittent, beamed or differently shaped source can be missed.

## Geometry fixed before photometry

Use [Swift's GRB table](https://swift.gsfc.nasa.gov/archive/grb_table.html/) for Swift bursts in 2005–2024 with a leading numeric redshift of at least 0.05, positive BAT 15–150 keV fluence and one-second peak flux, a positive T90 no longer than 600 s and an XRT or UVOT position with a reported 90% radius at most 5 arcsec. Take the smaller reported radius. Reject discrepancies over 5 arcsec if both qualify. These are catalogue cuts. They cannot establish that every redshift or association is correct.

For A, require fluence at least 5 × 10⁻⁶ erg/cm² **or** peak flux at least 5 photons/cm²/s. The stronger subset uses twice these thresholds. For B, permit 10⁻⁶ erg/cm² or 1 photon/cm²/s and prioritize the bright class when choosing visits. Brightness measures salience for a gamma-ray observer. Timing precision is a separate criterion, and is never inferred from brightness. Optical visibility of the burst itself is not required.

Use the [Gaia DR3 archive](https://gea.esac.esa.int/archive/) with the ADQL in [metadata.py](metadata.py), five-parameter solutions, G from 6 to 14.5, RUWE below 1.25, parallax S/N over 100, effective wavenumber 1.1–1.9 and distance up to 100 pc after the [Lindegren correction](https://doi.org/10.1051/0004-6361/202039653). Set parallax error to the quadrature sum of 1.15 times the reported error and 0.020 mas. This additional term is a sensitivity assumption. Use the published radial velocity with a 2 km/s floor added in quadrature, or 0 ± 60 km/s when unavailable.

Use the [MIT two-minute TESS target lists](https://tess.mit.edu/public/target_lists/target_lists.html) for sectors 1–96. Keep [FFI schedule](https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv) rows of positive duration, sectors with at least 18 d of listed observations and 20–33 d total span. Their first and last times in TDB define the fixed search extent, with gaps retained. These metadata approximate the two-minute observing span. Actual cadence validity is applied symmetrically in the detector. Require T magnitude 6–14, agreement within 1 arcsec of the motion-propagated Gaia position at sector middle, a second match farther than 20 arcsec in the selected Gaia catalogue, and one unambiguous TIC per Gaia source per sector. Nearby contamination still requires independent checks.

Convert the Swift UTC timestamp to barycentric TDB by adding the projected light time from the geocentre. The satellite orbit itself is negligible on this scale. Let n point from the solar-system barycentre to the burst, D be its Planck18 comoving distance, and x(t) the emitting position of the target star inferred from the light arriving at barycentric time t. The prompt-response arrival satisfies

```text
t = t_burst + [ |x(t)| + |D n − x(t)| − D ] / c
  ≈ t_burst + |x(t)| (1 − cos θ) / c.
```

[The forecast code](predict.py) evaluates the small curvature term without subtracting nearly equal distances. It advances the Gaia J2016 apparent position using the proper motion and radial velocity and iterates the arrival equation. The astrometry already refers to light arriving at the reference epoch, so no additional backwards propagation by the star's light travel time is appropriate.

Propagate distance error as delay times fractional parallax error. The angular term uses projected transverse separation times the positional error divided by c. A circular Gaussian converts the 90% burst radius to a one-axis standard deviation by division by √(2 ln 10). Add 0.25 arcsec in quadrature. Include proper motion and radial-velocity uncertainties, the full finite-distance term, T90 and 120 s of timing uncertainty in quadrature. The forecast error is `sd_t_d`. For scoring, add a further 10 min in quadrature for emitter location and response latency to obtain `sigma_d`. This is a prompt, approximately symmetric timing model. It excludes long response delays.

Require geometric delay at least 90 d and the nominal arrival within the metadata span. Choose the most precise bright A crossing per star with forecast error at most two days, resolving ties by fluence, then time and source identifier. Remove previous echo targets and lower-priority neighbours within 120 arcsec of another retained-list entry. For B, choose at most three additional clocks per A star with errors at most five days. Prefer bright clocks, then smaller error and higher fluence. Require a different GRB and a different sector for every visit to the same star, completely disjoint sector time spans and at least 30 days between any two predictions.

The [frozen sample](sample.json) has 694 A visits to distinct stars using 95 clocks. It reserves 397 B visits to 248 of those systems, using 197 distinct clocks across both stages. A has a median predicted uncertainty of 1.014 days. Ignoring stellar motion would move A predictions by a median absolute 0.54 hours and up to 12.34 hours. The median angular error contributes 22.5 minutes. These figures are forecasts before any light-curve quality cuts.

## Frozen pulse detector

Read public two-minute SPOC light curves. Verify the TIC, sector, camera, CCD and cadence. If unavailable, omit the visit without replacement and record it. Require CROWDSAP at least 0.80 and at least 7,200 good cadences inside the metadata span. A good cadence has zero quality flag and finite time, SAP flux, PDCSAP flux, background, both aperture centroid coordinates and positive finite flux errors. All samples in the event window must be good with consecutive cadence numbers. No interpolation over gaps.

Search each entire sector without using the predicted arrival. Try rectangular windows of three and five consecutive samples. On each side leave one guard sample then take eight baseline samples. Let L and R be the two side means, A the window mean minus max(L,R), and s the larger of the pooled within-side sample deviation and a sector noise floor. The sector floor is 1.4826 times the median absolute deviation of consecutive first differences divided by √2, with the median formal error as an additional lower bound for each flux series. For m window samples, the flux score is the smaller of

```text
A / [ s √(1/m + 1/8) ]
√m × [ second-highest window sample − max(L,R) ] / s.
```

Require positive excess in both flux series, both edge samples above max(L,R) + 0.15 A, and the difference between the two edge samples no larger in absolute value than max(0.65 A, 3s). Take the lower score of SAP and PDCSAP. These two reductions share pixels and are not independent confirmations. Reject events with a simultaneous absolute background or centroid excursion over five local noise units, using the difference between window mean and the combined side mean divided by s √(1/m + 1/16) for each diagnostic. Break ties by earlier time then shorter window. Keep only the strongest remaining pulse per visit, including weak peaks. If no pulse passes, its match score is zero. This whole-sector competition makes the detector conservative in active stars. Repeat with both flux series sign-inverted as a control.

## Confirmatory tests and independent predictions

**A. Timing enrichment.** For the strongest pulse at time p define u = (p − t) / σ, using the frozen arrival t and scoring error σ. The statistic is the sum of exp(−u²/2) across usable A stars. Under the null, permute the measured peak records, including null records, among usable stars within each TESS sector. Preserve all forecast times, uncertainties, gaps in the actual searches, sector boundaries, the measured distribution of artefact epochs and the number of trials. Singleton sectors contribute constants. Use 99,999 randomizations with a seeded generator and the inclusive add-one upper tail. Report the same test for negative excursions, the stronger brightness subset, a finer sector-by-camera permutation, and uniform random arrival phases within the same span of the same star. These are diagnostics.

**B. Transfer to an unrelated clock.** Only A peaks with |u| ≤ 2 can nominate their preselected B visits. No amplitude threshold applies to this population test. Publish these predictions before opening any B light curves. For a common parallax error, let a and b denote the A and B standard deviations due to parallax alone, and σA and σB their total scoring errors. Use the following conditional Gaussian prediction, in days.

```text
tB_given_A = tB + (a b / σA²) (pA − tA)
σB_given_A² = σB² − (a b / σA)²
estimated absolute parallax error = −epx × a (pA − tA) / σA²
```

This shares only parallax error. Remaining error terms are treated as independent, conservatively retaining uncertainty from common radial velocity. Compare the strongest independently selected B pulse against this narrower prediction with the same Gaussian match weight. Average the weights within each eligible star, then sum over stars. Permute B peak records among all usable B visits in the same sector, including the reserved non-nominated controls, keeping A fixed. Use 99,999 randomizations. Apply Bonferroni to A and B with a one-sided threshold of 0.025 each. If no B trial remains, declare B uninformative. The discovery and follow-up labels refer to data access order and need not be chronological.

**Guard against a common parallax offset.** In B, additionally permute inferred absolute parallax corrections in mas between nominated stars, keeping each star's own baseline times and conditional errors. Apply a transferred correction δπ as −delay × δπ / px. Compare the true pairing to 99,999 such permutations. Also fit a single shared correction across the population on a grid from −0.20 to +0.20 mas with 0.00005 mas spacing. A star-specific repeated effect must beat this best common shift, have an identity-permutation p ≤ 0.05 and include at least two distinct systems. Report ±0.020 mas shifts of the A catalogue as sensitivity checks. A calculation that merely prefers a common catalogue correction will not count as evidence for individual clocks.

## Vetting and power

Rank individual pairs by the product of both Gaussian match factors and the smaller pulse score. Report the maximum under the same B-sector randomizations to account for scanning the reserved follow-ups. Individual peaks are descriptive unless supported by both timing and independent checks. Inspect the best pair, the strongest high-scoring A coincidences and at least one out-of-window control using neighbouring stars on the same CCD at the same spacecraft cadence, target pixel files when available, background, centroid, shape, quality and recurrence away from predictions. Use an eight-unit minimum pulse score in both visits for an individual repeated candidate. Magnetic flares, stellar pulsations, blended stars, cosmic rays and spacecraft events remain alternatives. An unresolved instrumental or astrophysical origin precludes a technological claim.

Inject positive flat pulses lasting 6 and 10 minutes with random sub-cadence phase and per-sample amplitudes 3, 5, 10 and 20 times the local-series noise floor into measured photometry. Use a fixed-seed sample of A stars and repeat systems, include gaps, share a distance-error draw between A and B and draw other errors separately. Report both the chance of selecting the injected pulse as the strongest and the chance of passing the timing gate. This is sensitivity to the specified waveform after pipeline processing. It cannot provide a general bound on active systems.

The public scripts and aggregate measurements will be saved here. Large light curves, archive caches and temporary files remain outside version control.
