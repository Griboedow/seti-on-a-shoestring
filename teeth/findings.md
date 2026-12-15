# A terrestrial laser passes the two-colour test

**A spectral clock from the observatory appears in the stellar channel. None of the 48 predictions based on planetary velocities passed their later test.** The most promising one was a 39.31079 GHz spacing at LHS 1140 c. It beat 99.0% of comparison delays on 59 later nights. There were 48 opportunities to find a match at least this interesting. The adjusted rank was 0.478.

![Two panels comparing the calibration laser imprint across five pairs of exposures with all 48 planetary predictions](clocks.png)

A regular pattern of lines has two useful properties. Its frequency spacing predicts how often the pattern repeats. Its offset predicts where the lines should lie, even in a distant part of the spectrum. In two widely separated bands we measured the component at the same spacing and spectral offset. We then asked what motion brought the two measurements into agreement.

## The source we know is technological

On the first observing night of [HARPS laser commissioning](https://www.hq.eso.org/sci/activities/instcomm/harps_lfc.html) the observatory used a 25 GHz reference. It switched to 18 GHz on the following nights. The [first HD 75289 exposure from each of the first two nights](calibration.csv) had its highest two-band reference peak at **25.000024 and 18.000069 GHz**, respectively. These values are the nearest Fourier bins. The phase differences between bands were 0.020 and 0.116 radians. The measured spectrum of this star then showed a striking feature at the second laser setting, once we undid the barycentric correction to the wavelength grid.

We [predicted a repeat](https://github.com/Griboedow/seti-on-a-shoestring/blob/7aef1e0/teeth/leakage_plan.md) before opening the eight remaining exposures of HD 75289. Seven contained usable reference spectra. At their measured reference phases, the corresponding stellar spectra gave the following [results](leakage.csv).

| Clock and velocity correction | Both bands positive | Both at least two local scales above zero |
|---|---:|---:|
| Current laser, observatory frame | 7/7 | 3/7 |
| Current laser, original barycentric spectrum | 1/7 | 0/7 |
| Current laser, reversed correction | 1/7 | 0/7 |
| Other laser, observatory frame | 1/7 | 0/7 |

The three strong cases were all at 18 GHz. In each, just one of 60,294 trial delay bins beat the predicted one in the stellar channel. Across all nine usable exposures the median ratios of stellar to reference Fourier amplitude were 0.00113 and 0.00025 in the blue and red bands. They describe continuum-normalized spectra. Converting them into leaked photon counts would require an instrument model.

The last exposure had almost no usable reference light. Before computing its stellar response we [predicted a drop](https://github.com/Griboedow/seti-on-a-shoestring/blob/1dde8bd/teeth/dark_plan.md) below two scales in the blue. Over six minutes it fell from **2.67 to 1.24** at the preceding exposure's phase. The modulus fell from 2.71 to 1.37. The [five close pairs](dark.csv) in the left panel each use the first reference in that pair. The open circles show the last exposure. The pairs are correlated. The data support an instrumental imprint but cannot distinguish stray light from cross-talk or the calibration procedure.

These results are based on public data released from the HARPS LFC commissioning observations at the ESO 3.6-metre telescope under Programme ID 60.A-9036. See the [archive package](https://archive.eso.org/wdb/wdb/eso/pkg_cont/query?pkg_id=162427) and [input file hashes and coverage](laser_files.csv).

## The search at other stars

The [protocol](https://github.com/Griboedow/seti-on-a-shoestring/blob/d5971df/teeth/protocol.md) specifies how we handled motion, finite exposure times, multiple tests and missing wavelengths. We used the same 1,190 spectra of ten hosts as the [single-line study](../doppler/findings.md). We had seen those results, including the later nights. Before calculating periodicities in the later spectra, we [published the exact grid positions and phases](https://github.com/Griboedow/seti-on-a-shoestring/blob/1759796/teeth/predictions.csv) of three early peaks for each of 16 orbital models of 13 planets. Of these 48 predictions, 11 had positive projections in both bands in the [later spectra](checked.csv). Ten of the 48 beat all three control trajectories. None met both rank requirements.

| Best three after both rank tests | Spacing, GHz | Blue | Red | Rank among delays | Velocity shuffle rank | Adjusted |
|---|---:|---:|---:|---:|---:|---:|
| LHS 1140 c | 39.31079 | 1.26 | 1.43 | 0.00997 | 0.00755 | 0.478 |
| K2-18 b | 20.53093 | 1.40 | 1.18 | 0.01403 | 0.01270 | 0.673 |
| L 98-59 b | 56.16068 | 1.15 | 1.40 | 0.01615 | 0.00780 | 0.775 |

The two projections use the same phase and units of local spectral scatter. A value of 1.26 carries little information on its own. The rank reflects the smaller of the two projections and the requirement for both to have the predicted sign. The delay and velocity tests are strongly correlated, so we take the larger rank fraction and multiply by 48. We do not multiply their probabilities. These conditional comparisons cannot assign a probability of technology.

For an independent check we [selected the three predictions above](../prism/protocol.md) after seeing these rankings. Two have public ESPRESSO spectra. The physical stability and velocity accuracy needed for such a test are stringent. An error in orbital phase or actual emission confined to one colour could defeat it.

## Follow-up results

The [independent spectra](../prism/findings.md) did not confirm any of the three patterns. In [448 full artificial searches](recovery.md), a regular spectrum could also produce additional apparent clocks at harmonics and offsets characteristic of the two wavelength bands.

## Reproduction

Run in this directory with the [repository environment](../requirements.txt). The laser and plot steps work without the large stellar survey. For the other steps first reproduce the [HARPS inputs](../doppler/findings.md). The artificial signals run separately under a [fixed plan](recovery_plan.md).

~~~sh
python calibrate.py
python leakage.py
python dark.py
python search.py
python search.py --late
python figure.py
python recover.py
~~~

The [lock](lock.json) uses SHA-256 with LF line endings. On 50 direct Fourier comparisons covering both bands, five velocities and five grid positions, the [largest numerical error](interpolation.csv) was 0.000108 times the root sum of squared input samples. The laser branch uses individual spectra divided by a 501-pixel smoothed baseline. The planet branch removes a median stellar template separately in each time split. Their sensitivities cannot be equated.
