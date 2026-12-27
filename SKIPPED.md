# Searches we skipped

Before any deeper analysis we check original papers, catalog releases, public analyses and earlier tests here. We cite a known result and stop that branch. A follow-up needs a distinct prediction that could change the conclusion. [Two examples](review/precedents.md) show how we apply this rule.

| Existing search | Why skip this version? |
|---|---|
| [Kepler event coincidences](https://github.com/JeffLCoughlin/EphemMatch/blob/9178ff30c5916d3459c63a222abf6f6f42cd713b/AllMatchesSorted.txt#L393-L412) | KOI 4182.01 shares clocks with two targets linked in [DR25 Table 8](https://content.cld.iop.org/journals/0067-0049/235/2/38/revision1/apjsaab4f9t8_mrt.txt) to KIC 9541127. [Gaia points to the same binary](blind/clocks/findings.md). |
| [Contardo & Hogg, p. 12](https://arxiv.org/pdf/2403.18941#page=12) | Gaia DR3 2256421065353454464 was already a possible RS CVn variable. We [tested the infrared response to optical fading](blind/balance/findings.md). |
| [V441 Cep](https://arxiv.org/abs/astro-ph/9912270) | The EA period is known. The [two WISE visits](blind/merge/findings.md) test retention by a catalog cut. |
| [HD 189733 b Fe I profiles](https://doi.org/10.1051/0004-6361/202557655) | The moving shadow and [chromatic radii](https://arxiv.org/abs/2612.02146) were studied. We [tested common dilution across nights and elements](blind/lines/findings.md). |
| [Extinction behind HD 107146](https://arxiv.org/abs/1806.10532) | The 2004–11 comparison and a 2011 baseline were studied or proposed. Our [2017–19 test](blind/shadow/findings.md) fixes a narrow moving component at the ALMA radius. |
| [HD 139139 as an unusual target](https://seti.berkeley.edu/exotica/BL_Exotica_20E_Notes.pdf#page=207) | [The 28 K2 dips](https://arxiv.org/abs/1906.11268) are known. Breakthrough Listen already lists the star as Exotica 697 and [searched it at Green Bank](https://arxiv.org/abs/1910.03711). |
| Infrared variability of LHS 1817 in [March](https://irsa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+designation%2Cvar_flg%2Ccc_flags%2Cw2mjdmin%2Cw2mjdmax+FROM+allsky_4band_p3as_psd+WHERE+CONTAINS%28POINT%28%27ICRS%27%2Cra%2Cdec%29%2CCIRCLE%28%27ICRS%27%2C91.3742249%2C60.8206233%2C0.001%29%29%3D1) and [September](https://irsa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+designation%2Cvar_flg%2Ccc_flags%2Cw2mjdmin%2Cw2mjdmax+FROM+allsky_3band_p3as_psd+WHERE+CONTAINS%28POINT%28%27ICRS%27%2Cra%2Cdec%29%2CCIRCLE%28%27ICRS%27%2C91.3742249%2C60.8206233%2C0.001%29%29%3D1) 2010 | WISE already flagged W3 and W2 respectively. The [orbital comparison](review/precedents.md#lhs-1817) is a retrospective measurement. |
| [Nearby K2 stars at the HD 139139 dips](https://arxiv.org/abs/1906.11268) | The discovery team checked the ten nearest stars. Our [output controls](resolve/neighbors/findings.md) exclude those ten and test the same physical column and bright stars across the channel. |
| [HD 139139 total-light reconstruction](halo/findings.md) | The earlier fit learned from the full image. Our [wing test](resolve/light/findings.md) hides the saturated column even during training. |
| [WISE wings at LHS 1817](wings/findings.md) | Earlier fits removed the core. The [new measurements](resolve/detector/findings.md) directly sum unsaturated central pixels and use the field to model detector response. |
| [HD 139139 in ASAS-SN](https://arxiv.org/abs/1906.11268) | The discovery team checked general variability. We [matched exact observation times](outside/ground/plan.md) to all 28 dip windows. |
| [Individual TESS dips at HD 139139](https://mysteriesdept.com/mysteries/hd-139139-random-transiter/sessions/SES0DD2HD6KQY7P/session-1-the-2025-tess-data-searched-and-the-k2-dips-put) | A search already reported a marginal event. We [tested the other predicted spacings](outside/repeat/plan.md) while masking that event. |
| [The spectroscopic binary LHS 1817](https://arxiv.org/abs/2004.11225) | Its orbital period is known. We [test later infrared light](five/remnant/plan.md) against the 2010 phase across two seasons and two time intervals. |
| [HD 139139 pointing and pixel tests](https://mysteriesdept.com/mysteries/hd-139139-random-transiter/sessions/SES0DD2HD6KQY7P/session-1-the-2025-tess-data-searched-and-the-k2-dips-put) | Pointing correlations and a free column loss were studied. We [test a proportional gain change within the column](five/irregular/plan.md) against confirmed transits. |
| [Gaia scan-angle artifacts](https://arxiv.org/abs/2212.11971) | The spurious periods are known. We [separate the C48 validation gain](five/alias/plan.md) into a part shared with scan angle and a residual. |
| [Estimating disk radii from unresolved spectra](https://arxiv.org/abs/1509.04032) | Grain-dependent radius estimates exist. We [maximize the 12.8 µm centroid shift](five/secondary/plan.md) over mixtures under W3, W4 and energy constraints. |
| [Gaia eclipse localization](https://doi.org/10.5281/zenodo.25537876) | We [predict shifts in separate NEOWISE seasons from the dilution needed to hide a gray eclipse](transitfront/veil/centroid.md). |
| [TRAPPIST-1 e atmosphere fits](https://arxiv.org/abs/2509.05414) | The four transmission spectra have been analyzed. We [transfer an odd contact profile](limbpair/plan.md) and [predict the visit ordering in a separate band](limbpair/stellar.md). |
| [AS-049 KIC 8633785](https://doi.org/10.5281/zenodo.25618859) and [the J1812 correction](https://github.com/macrogrants/skydex/blob/f205d7195f75d4dc7d2f4ef040277e73ab3c698f/findings/followups/j1812-1926-decade-opaque-occultation/mid-infrared-fade-and-2011-dip.md) | Earlier reports identified long dimmings. We [bound every gray mask and test two late infrared forecasts](transitfront/veil/plan.md). |
| [Excess oxygen at GD 61](https://doi.org/10.1126/science.1239447) | The oxygen excess has been measured. We [bound arbitrary recent delivery profiles](debrisoxygen/plan.md). |
| [Refractory enrichment at PG 1225−079](https://arxiv.org/pdf/1302.4799#page=19) | High Ca and Ti are known. We [bound contrasts across mixtures and settling times](debrisoxygen/material.md). |
| [High-cadence TESS flare profiles](https://doi.org/10.3847/1538-4357/ac426e) | The 20 s morphology is studied. We [compare missing fluence in simultaneous coadds](flarecore/plan.md) inside those peaks. |
| [Joint Cepheid radius fits](https://ui.adsabs.harvard.edu/abs/2015A%26A...584A..80M/abstract) | Earlier work combined photometry, velocities and interferometry. We [transfer a fixed clipping level from angular size to infrared light](transitfront/limbcap/plan.md). |
| [Rings in stellar velocities](https://ui.adsabs.harvard.edu/abs/2017MNRAS.472.2713D/abstract) | Rings already have a predicted Rossiter–McLaughlin signature. We [transfer two detached shadow positions into photometry](transitfront/outriders/plan.md). |
| [Optical night hemispheres](https://doi.org/10.1088/0004-637X/804/2/150) | Optical phase curves have been measured. We [bound every thermal mixture and test a stellar impostor](nightside/plan.md). |
| [Flare-driven fluorescence](https://doi.org/10.1093/mnras/stz1842) | The mechanism has been proposed. We [constrain a measured UV pulse and joint visibility](fluorescence/plan.md). |
| [Fast flare substructure](https://doi.org/10.3847/1538-4357/ac426e) | The structures are known. We [test impulse flags on paired TESS samples](quality512/plan.md). |
| [Scattered stellar light echoes](https://doi.org/10.3847/1538-3881/ac05be) | A delayed flare can preserve its waveform. We [predict opposite-star eclipse colors](transitfront/farside/plan.md). |
| [Maser line overlap](https://doi.org/10.3847/1538-4365/ad7d80) | The WX Ser velocity tracks have been studied. We [test exact multiples](radiofront/multiples/plan.md). |
| [ATLASGAL line velocities](https://doi.org/10.1051/0004-6361/202346227) | Velocity differences were measured. We [transfer both sidebands in frequency units](radiofront/sidebands/plan.md). |
| [Neighboring Kepler flares](https://doi.org/10.1093/mnras/stab166) | Nearby flaring stars have been identified. We [predict repeated positions and fluence in restored charge](offaxis/plan.md). |
| [A point hidden halfway between two stars](midpoint/protocol.md) | Earlier work modeled its paired contact times. We [bound the flux missing in both eclipses](transitfront/twice/plan.md) without assigning a shape or position. |
| [X-ray eclipse ephemerides](https://doi.org/10.1051/0004-6361/201425191) | Orbital clocks are established. We [test central excess in two instruments](transitfront/darktime/plan.md). |
| [Occultation in microlensing](https://doi.org/10.1086/342880) | Finite lenses can hide images. We [predict two finite intervals of half the excess flux](transitfront/annulus/plan.md). |
| [Cold stellar halos](https://arxiv.org/abs/2608.31153) | The idea is published. We [test a thermal radio tail on VLASS images](heatfront/cold/findings.md). |
| [Directional shifts in SRSC v2](https://doi.org/10.5281/zenodo.23875628) | All 5,567 selected radio positions lie on a 0.1° grid. Use the [archived scalar distances](radiofront/photocenter/findings.md) instead. |
| [Technetium in stellar spectra](https://arxiv.org/abs/2612.32630) | A survey already covered 222 stars. We [compare metal ratios between binary components](twinspectra/plan.md). |
| [NANOGrav time patterns](https://doi.org/10.5281/zenodo.25159355) | Periods, chirps and pulse trains have been tested. We [predict a change across frequency](radiofront/bands/plan.md). |
| [Kepler Trojan search](https://doi.org/10.1088/0004-637X/774/2/156) | Extra periodic dips near the triangular points have been sought. We [test a trade in depth](transitfront/lagrange/findings.md) between the two positions. |
| [Eclipse depth variations](https://doi.org/10.3847/1538-3881/ae0f15) | Depth changes are already monitored. We [predict flux during eclipse and in a second band](transitfront/shutter/findings.md). |
| [Microlensing as a SETI target](https://doi.org/10.3847/0004-637X/828/1/19) | Amplification alone is an existing proposal. We [predict pulses at equal steps of image angle](transitfront/gain/plan.md). |
| [G 249-36 at 3 GHz](https://arxiv.org/abs/2611.31943) | The radio association, variability and co-motion of LHS 1817 are known. We [test its orbital phase and low-frequency spectrum](heatfront/radio/findings.md). |
| [Orbital gamma-ray modulation in spiders](https://arxiv.org/abs/2510.11699v2) | The modulation is known. We [test the intercepted wind power and spin delays](heatfront/spiders/plan.md). |
| [Subminute TESS flashes](https://seticommons.org/problems/cg-tess-20s-subminute-flashes) | A positive pulse search is listed. We [compare the loss of negative pulses in two sums](shutterloss/plan.md). |
| [Planet–flare phases](https://doi.org/10.1093/mnras/stad3398) | Orbital clustering has been studied. We [compare removed charge to a transit image](dropped/plan.md). |
| [Chaotic pulse timing](https://arxiv.org/abs/nlin/0211019) and our [logarithmic wait test](chaos/burst_timing/protocol.md) | Binary phase sectors give the [same two allowed innovations](chaos/sector_reference/limits.md). Skip another wait search and measure angular reference recovery instead. |
| [HARPS laser survey](https://arxiv.org/abs/2508.08628) | A narrow-line scan already covers 2,821 stars. |
| [Project Hephaistos II](https://arxiv.org/abs/2405.02927) | The Gaia, 2MASS and WISE excess search already covers five million sources. |
| [SN 1987A and TESS](https://arxiv.org/abs/2402.11037) | The 32 well-timed stars in the continuous viewing zone were checked. |
| [Accelerated stars in Gaia DR3](https://arxiv.org/abs/2608.16060) | The nearby-star acceleration screen already covers 406,984 sources. |
| [Quantum SETI](https://arxiv.org/abs/2104.06446) | Photon antibunching and time-bin spectral combs are published proposals. A proposal alone does not establish an observational result. |
| [Paired classical and quantum channels](https://arxiv.org/pdf/2205.11816#page=11) | This indirect signature of teleportation is already proposed. Neither the delay nor the two energies are fixed. |
| [Generic radio autocorrelation](https://arxiv.org/abs/1506.00055) | The Allen Telescope Array already searched for repeated waveforms. The [paired-envelope test](chaos/protocol.md) predicts an alternating match at a fixed delay in later visits. |
| [RAVE distance discrepancies](https://arxiv.org/abs/1804.08351) | Spectroscopic dimming and an infrared follow-up were already tested. |
| [Kepler warm dust](https://academic.oup.com/mnras/article/426/1/91/1012043) | An infrared excess search already covers about 180,000 stars. |
| [ZTF common nights](https://seticommons.org/problems/cg-ztf-common-night-coincidences) | Same-night coincidences with ASAS-SN follow-up are already proposed. |
| [WISE centroid cuts](https://doi.org/10.3847/1538-3881/153/2/54) | Star–excess offsets in unWISE images are an established blend check. |
| [WISE short-period binaries](https://academic.oup.com/mnras/article/493/2/2271/5734513) | Period searches in the W1 light curves already exist. |
| [Broadband stellar radio](https://arxiv.org/abs/2611.31943) | VLASS already covered 210,191 nearby stars. [Population stacking](https://seticommons.org/problems/r2-rad-stacked-continuum-mean-leakage) is also proposed. |
| [Radio proper motions](https://arxiv.org/abs/2306.08059) | FIRST, VLASS and RACS were already matched for moving stars. |
| [Processed material in white dwarfs](https://arxiv.org/abs/2605.29811) | A meteorite comparison exists. [Rechecking the same candidates](https://seticommons.org/problems/fu-art-polluted-wd-processed-composition) is proposed. |
| [Duplicate eclipse clocks](https://arxiv.org/abs/1401.1240) | Matching periods and epochs already identifies contamination in Kepler and [K2](https://arxiv.org/abs/2402.07903). |
| [Wavelength-dependent orbits](https://arxiv.org/abs/1203.0341) | Ordinary companions can reverse the apparent orbit. The sign change alone has already been modelled. |
| [Signals at Earth mid-transit](https://arxiv.org/abs/2610.07065) | The Allen Telescope Array already surveys the antisolar direction. |
| [Sub-minute TESS flashes](https://seticommons.org/problems/cg-tess-20s-subminute-flashes) | A search of 20-second data is already proposed. |
| [Project META](https://seti.harvard.edu/seti/meta.html) | Hydrogen-line searches already used the local, Galactic and microwave background frames. |
| [Beam interception](https://arxiv.org/abs/1410.7796) | Simulations already estimated the chance of crossing a beam between stars. |
| [Flat-topped flares](https://doi.org/10.3847/1538-4357/ac426e) | A sample of 24 is known. [Generic shape anomalies](https://arxiv.org/abs/2606.23482) were also surveyed. |
| [Fixed-delay flare echoes](echoes/findings.md) | The earlier two-epoch test already searched for copies of individual flares. |
| [WISE band correlations](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec2_2a.html) | The archive already gives adjacent-band correlations and their significance. |
| [Simultaneous Gaia and TESS flares](https://arxiv.org/pdf/2612.02744#page=13) | Six catalogue events already match by time. |
| [Infrared orbits of polars](https://doi.org/10.1088/0067-0049/219/2/32) | WISE already measured orbital brightness changes in magnetic binaries. |
| [EvryFlare](https://arxiv.org/abs/2010.00604) | Simultaneous ground and TESS photometry already measured superflare temperatures. |
| [Kepler DR25 odd/even vetting](https://doi.org/10.3847/1538-4365/aab4f9) | Alternating depths already identify suspect eclipsing binaries. We [require two planets](orbitchecks/findings.md#two-alternating-planets) of one star to repeat their patterns. |
| [Two-band variability in infrared outliers](https://arxiv.org/abs/2403.18941) | Contardo & Hogg already measured the Stetson index for the infrared sample. We [predict specific later changes](irchecks/plan.md). |
