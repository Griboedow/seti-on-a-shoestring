# LHS 1817 moves by less than the red dwarf does

Gaia measures the centre of light of this unresolved binary. Allowing for the white dwarf's light changes the inferred companion mass from **0.683 to 0.804 solar masses**. The second value assumes a hydrogen atmosphere and the temperature–gravity relation inferred from the ultraviolet spectrum. The estimated inclination is **31.3°** to the line of sight for the orbit normal, folded into 0–90°. The data constrain the motion much more directly than the optical light ratio.

This is an independent reduction of the **same Gaia epochs** as the [prospective orbital test](../wobble/protocol.md). The analyst knew the prediction had succeeded and worked from that protocol and the raw FITS, without consulting the other analysis code or numerical fits. The following checks are exploratory.

![The two mass constraints cross near a 7.3 percent contribution to Gaia G. Subtracting the model white dwarf reduces the blue excess relative to nearby red stars.](photocentre.png)

## What the camera measures

[Winters et al. (2020), Table 5](https://arxiv.org/pdf/2004.11225#page=15) measured the projected M-star orbit, 0.0035702 AU, and spectroscopic mass function, 0.06321 solar masses. For companion mass M, red dwarf mass m, white dwarf fraction β of total G light and parallax π in milliarcseconds, the circular model gives

~~~text
sin i = [0.06321 (M + m)²]^(1/3) / M
a_photocentre = π × 0.0035702 / sin i × [1 − β (M + m) / M]
~~~

The bracket is important. Both stars move around the barycentre in opposite directions. At the fitted solution the separation scale is 0.562 mas and the M-star orbit is 0.421 mas. The light from the companion reduces this to **0.380 mas**. A change of 0.01 in β at fixed geometry moves the photocentre by up to 0.0056 mas. The M dwarf's radius of 0.29 solar radii subtends just 0.083 mas, so surface brightness variations confined to that star alone could not move its own centroid through the fitted orbit.

### A physical estimate of the missing light

[O’Brien et al. (2026), Table 3 and §4.1](https://arxiv.org/pdf/2607.11320#page=5) fitted HST observations with an M-star proxy and a hydrogen atmosphere. They report approximate temperatures of 6,200, 6,300 and 7,200 K at log g of 7.87, 8.00 and 8.80. These are **coupled solutions**. The published temperature range reflects alternative gravities. The ultraviolet spectrum has red-leak and calibration limitations. The mass of the M dwarf is 0.27 ± 0.01 solar masses.

I interpolated temperature linearly between those anchors, holding the end temperatures outside the interval. I evaluated the Montréal [pure-hydrogen Table_DA](https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_DA) by cubic splines in log g and temperature. The [model description](https://www.astro.umontreal.ca/~bergeron/CoolingModels/) gives the atmosphere prescriptions and thick-hydrogen evolutionary sequences. Inverting the tabulated mass on that curve gives absolute magnitudes at a trial mass. I divided the predicted flux at the fitted parallax by the measured combined flux in the same Gaia DR3 band. This assumes negligible interstellar extinction.

| Companion mass, solar | Model temperature, K | Share of G | Share of BP | Share of RP |
|---:|---:|---:|---:|---:|
| 0.50 | 6,200 | 10.6% | 36.7% | 4.9% |
| 0.64 | 6,393 | 8.8% | 31.0% | 4.0% |
| 0.804 | 6,674 | **7.3%** | **26.3%** | **3.2%** |
| 1.03 | 7,068 | 5.1% | 19.0% | 2.1% |
| 1.11 | 7,200 | 4.2% | 16.0% | 1.8% |

The combined catalogue G is 12.296865 in DR3 and 12.301798 in DR4. The [passband check](passbands.csv) uses a Planck continuum only for **the change** in the companion's magnitude between [EDR3](https://www.cosmos.esa.int/web/gaia/edr3-passbands) and [DR4](https://www.cosmos.esa.int/web/gaia/dr4-passbands), integrating photon counts through both published response curves and applying their Vega zero points. The DA grid still sets the absolute flux. Using either DR4 curve gives about 0.802 solar masses. This small shift does not calibrate Gaia's centroid response to an unresolved pair of different colours.

## Independent checks on the orbit

I used [Gaia DR4 epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html), the AF validity cuts from the protocol, and [the along-scan equations of Sahlmann et al.](https://arxiv.org/abs/2612.02820). I added the barycentric correction to the effective times since J2010.0 TCB and converted to TDB for the spectroscopic clock. At each CCD the scan components on east and north are sin ψ and cos ψ. I projected the position, proper motion and two harmonic components along that direction and used the supplied along-scan parallax factor.

The primary estimator takes the median of the individual CCD residuals after removing motion through the scan during one visit. It adds back the mean model for the visit and repeats the linear fit three times. This avoids applying a median directly to coordinates with different scan directions. The nonlinear fit jointly solves for mass, orientation and parallax while eliminating sky position and proper motion by least squares. The long axis multiplies the sine of the spectroscopic phase and the short axis multiplies its cosine. Both senses were fitted. In [fits.csv](fits.csv) θ runs from east towards north for the sine coefficient. The opposite sense gives 0.231 mas RMS, compared with 0.074 for the selected sense and 0.253 without an orbit.

| Reduction | Visits | WD mass, solar | Residual RMS, mas |
|---|---:|---:|---:|
| Median across CCDs | 114 | 0.804 | 0.074 |
| Arithmetic mean | 114 | 0.802 | 0.074 |
| Inverse-variance mean within visits | 114 | 0.803 | 0.069 |
| Matched CCDs on target alone | 103 | 0.810 | 0.077 |
| Matched CCDs after field subtraction | 103 | 0.808 | 0.091 |
| Extra detector and colour terms | 114 | 0.791 | 0.056 |

The extra terms include field of view, detector row, across-scan position and rate, fraction using gate 12 and mean along-scan colour factor. Their improvement in scatter suggests residual calibration structure. The two fields of view separately give 0.767 and 0.858 solar masses. Separate fits to AF1 through AF9 span 0.745–0.871. The first 50 and last 64 visits give 0.731 and 0.841. These splits share the same source, instrument and orbital assumptions.

### A second star in the same exposures

The reference star 1005873579719940736 is 29.7 arcsec away at the tangent points. I required a unique match within one second of on-board time in the same field of view and detector row, with at least five common valid CCDs. This left [103 matched visits](paired.csv) in 34 time groups and 913 pairs of CCD measurements. The median absolute on-board offset was 0.379 s and the median separation across the scan was 108 AF1 pixels. I fitted the field star's own position, proper motion and parallax on the matched visits, subtracted its residual on each visit from the target and refitted the orbit.

* The [visit residual correlation](correlations.csv) is −0.124 with a group-weighted 95% resampling range of −0.342 to +0.048. Subtraction adds noise. It changes the mass by only −0.002 solar masses on this subset.
* Within visits, after subtracting the fitted motion and each visit's median residual, corresponding CCDs show a small positive correlation of +0.077, rising to +0.105 for equal gates. The group-weighted ranges are +0.014 to +0.145 and +0.031 to +0.210. These exploratory intervals reweight the fitted residuals. The 913 pairs are correlated.
* [No duplicated target visit](identifiers.csv) was found among 122 raw rows. The minimum spacing is 6,394 s. Two [reference-star records](field_details.csv) differ by 2.048 ms on the on-board clock but their eight common exposure centres differ by only 15–135 ns. Gaia's astrometric solution used only the second set. Neither enters the unique paired sample.
* At the first field visit, BJD 2456905.392, Gaia used none of the nine AF measurements for the along-scan solution. AF6 alone has a +12.00 mas residual. Its formal calibration component, obtained by quadrature subtraction of the image-fit error, was 0.775 mas. The median for 31 other field measurements on AF6 with the same gate was 0.056 mas and their maximum 0.063 mas. This points to a calibration problem without identifying its exact cause. No target visit coincides. The [free ellipse at the binary clock on the field star](field.csv) shrinks from a 0.065 mas semimajor axis using the ordinary mean to 0.008 mas using the median.

## How uncertain is the mass?

I assigned one independent exponential weight to each of 36 whole time groups, separating groups at gaps over a day. Each of 4,096 draws also perturbs the Winters period and epoch, the M-star mass, and one shared velocity amplitude that scales the projected length linearly and the mass function cubically. Published marginal errors are treated as Gaussian. The orbit sense stays fixed. The [central 68% range](uncertainty.csv) is **0.772–0.845 solar masses** and the 95% range is **0.747–0.902**. The paired fit, re-estimating the reference trend at each draw, gives 0.771–0.857 at 68%. A whole-group residual sign reversal gives 0.769–0.843. [Leaving out one group](delete_group.csv) yields 0.788–0.834.

These are conditional spreads. They omit uncertainty in the assumed atmospheric family, correlated catalogue errors, non-circularity and activity. Holding the WD temperature fixed at 6,200 or 7,200 K gives 0.778 or 0.833 solar masses. Shifting the whole temperature relation by ±300 K gives 0.786–0.822. The residual RMS differs by less than 0.001 mas between zero and 10% fixed G light. Astrometry alone can trade light against mass.

## Is the predicted blue light plausible?

I compared the observed colour to [5,964 stars](comparison_stars.csv) in the [Gaia Catalogue of Nearby Stars](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/649/A6). The cuts require parallax above 10 mas, parallax signal-to-noise above 50, RUWE below 1.3, no multiple-peak flag, WD probability below 0.2, G/BP/RP flux signal-to-noise above 100/30/100, and J and Ks errors below 0.05 mag. The stars are within 0.75 mag in absolute Ks, 0.15 in RP−Ks and 0.10 in J−Ks of the observed binary. I fitted robust local planes for BP−RP and G−RP versus absolute Ks and RP−Ks. The comparison stars stay fixed when the trial WD flux changes. I subtract the model in all four bands used by the planes, including Ks.

The combined BP−RP of 2.875 is bluer than the fitted 3.194. Subtracting the DA model reduces the residual from −0.319 to **−0.066 mag**, comparable to a 0.070 mag robust scale. The G−RP residual falls from −0.035 to +0.003 mag. Matching the median BP−RP residual using the DA spectral shape alone gives β near **8.7%**, with a 7.3–10.4% range from the control residual percentiles. [Alternative selections](colours.csv) give central values near 8–9%. This is a plausibility check on the model. The same catalogue colours enter it, and magnetic activity, metallicity, unresolved binaries and non-simultaneous measurements can change the colours. I did not combine it with the mass fit as additional independent evidence.

## Reproduction

Run from this directory using the [repository environment](../requirements.txt). [epochs.py](epochs.py) reads the two existing FITS under the sibling study's scratch directory or requests them from [ESA DataLink](https://gea.esac.esa.int/data-server/data) into local scratch. [fit.py](fit.py) verifies a hash of the numerical input arrays sorted by transit ID to allow different FITS creation dates. [light.py](light.py) queries the [Gaia Archive](https://gea.esac.esa.int/archive/) by source ID and checks the May 2026 Montréal table hash. [colours.py](colours.py) reuses the nearby-star study's GCNS table or requests the required columns from VizieR. No orbit fit from another analysis is read.

~~~sh
python fit.py
python checks.py
python uncertainty.py
python passbands.py
python colours.py
python figure.py
~~~

The passbands are from ESA/Gaia DPAC and the CU5/PhotPipe team, including P. Montegriffo, F. De Angeli, M. Riello, M. Bellazzini, E. Pancino and D. W. Evans. See [Riello et al. for EDR3](https://doi.org/10.1051/0004-6361/202039587) and [Evans et al. and Montegriffo et al. for DR4](https://www.cosmos.esa.int/web/gaia/dr4-papers). The empirical comparison uses Gaia and 2MASS through the GCNS.
