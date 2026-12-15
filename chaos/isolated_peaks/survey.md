# A 1 μs pulse sample independent of the FRB observations

**Vela is a candidate for resolving ordinary bright microstructure.** In earlier observations at 2.30 GHz, [Kramer et al., Table 1](https://arxiv.org/abs/astro-ph/0203126) found microstructure in 85% of 122,280 rotations, with a characteristic width of 130 ± 40 μs. The rare giant micropulses alone would give too few events. These historical figures motivate the target. They do not measure isolation or usable contrast in the new files.

In the [FRB sample](../source_phase/survey.md), rotating only the narrow excess above a bright envelope can leave a much smaller net angle shift than rotating the whole peak. Vela offers 1 μs sampling across about 1,640 rotations. The recurring pulse profile provides a different reference.

**Proposed prediction.** Use total intensity to select narrow, high-contrast peaks. Learn each channel's typical polarization direction at that spin longitude from other rotations. If a pair of angular offsets from that direction recurs, use one group of channels to predict the sign on another group in later rotations. Compare with controls matched in longitude and brightness. Check ordinary polarization modes, smooth angle swings, gain changes, clipping and correlated noise. A real pulse can vary coherently across frequency without intentional modulation. This survey inspected metadata only. The new receiver, thresholds and validation split still need to be fixed before testing.

## Archive and identity

[Bailes et al. (2019), Parkes P981, CSIRO, CC BY 4.0](https://doi.org/10.25919/5c7eb4c36b45f) describes a coherent-dedispersion test. [Collection metadata](https://data.csiro.au/dap/ws/v2/collections/38422) and the [first raw file](https://data.csiro.au/dap/ws/v2/collections/38422/downloadfile?fileName=raw/uwl_181116_134631_0.sf) are public. Change the final index from 0 through 10. The server returned HTTP 206 for bytes 0–59,239 of each 24,428,586,240-byte file. This contains the headers and first row's metadata, ending before the first sample.

* Each header identifies J0835−4510, the J2000 designation of B0833−45, with RA 08:35:20.600, Dec −45:10:34.800, TRACK mode, Parkes UWL and Medusa. The [Vela timing paper](https://arxiv.org/abs/1911.04934) gives the same identification and matching coordinates. These establish the target of the pointing. Pulse detection remains to be checked.
* UTC starts at MJD 58438 plus 49,591.0000415 s, 2018 November 16. Use STT_IMJD, STT_SMJD and STT_OFFS for each file. DATE-OBS is common to the scan. Files 0–9 advance by 14.680064 s each. File 10 repeats file 9's start and first-row metadata despite an incremented NSUBOFFS. Exclude it. The remaining 146.80064 s span approximately 1,642 rotations. SCANLEN is the requested duration, not coverage.
* Other promising headers failed the timing or polarization preference. [Crab PX500](https://doi.org/10.25919/tcpj-gv88) file `uwl_240528_022847_19.sf` at 1 μs has only AA+BB. [Parkes P1170 Crab](https://doi.org/10.25919/6y4j-nj62) file `uwl_221012_175122_0.sf` has four products but 64 μs spacing.

## How to read a short segment

Each file has 28 SUBINT rows of 524,288 time samples. With zero-based row $r$, the byte position is $25920 + 872448552r$. Offsets below are relative to that position. FITS numbers use big-endian byte order.

| Offset | Content | Interpretation |
|---:|---|---|
| 0 | Five doubles | Index, duration, midpoint, auxiliary DM and RM |
| 40 | DAT_FREQ, 1,664 doubles | First 416 centers descend from 4028 to 708 MHz by 8 MHz. The rest are zero. |
| 13,352 | DAT_WTS, 1,664 floats | First 416 apply, the rest are padding. |
| 20,008 | DAT_OFFS, 1,664 floats | Four products × 416 channels |
| 26,664 | DAT_SCL, 1,664 floats | Same layout |
| 33,320 | DATA, 872,415,232 unsigned bytes | C-order shape (524288, 4, 416), with 1,664 bytes per μs |

Read only the required part of DATA and split requests crossing row boundaries. Reconstruct each product as `(float(code) − 127.5) × DAT_SCL + DAT_OFFS`. Refresh metadata for each row. Unit weights coexist with nonfinite scales in some low-frequency channels. Require positive weights and finite offsets and nonzero finite scales for every product used. The first rows in files 0–9 have 400–404 jointly usable channels by these metadata checks. The SCALE label “FluxDen” does not establish absolute flux calibration.

[PSRFITS conventions](https://www.atnf.csiro.au/research/pulsar/psrfits_definition/PsrfitsDocumentation.html) give AABBCRCI with CR and CI the real and imaginary parts of A* B, where the star denotes conjugation. In stored receptor order use $(I,Q,U,V)=(AA+BB,AA-BB,2CR,2CI)$ in the [PSR/IEEE convention, Eq. 14 and Table 1](https://arxiv.org/abs/0912.1662). The header gives FD_POLN=LIN, FD_HAND=−1, FD_SANG=0°, FD_XYPH=0°, BE_PHASE=+1, BE_DCC=1, BE_DELAY=0 and CAL_MODE=OFF. Swapping the linear receptors reverses Q and V. The feed symmetry angle also sets a fixed rotation. No additional lower-sideband conjugation is indicated. Work in a consistent instrumental basis. Without gain, phase and leakage calibration, absolute sky angles and circular handedness remain uncertain. These are detected correlation products, with no common electric-field phase.

## Timing and data volume

Use 89,397 μs as a provisional topocentric period. The [published Vela glitch row at MJD 57734.4](https://arxiv.org/abs/1911.04934) gives a pre-glitch frequency of 11.186433252 Hz, derivative −1.556383 × 10⁻¹¹ Hz/s and fractional jump 1.4332 × 10⁻⁶. A linear extrapolation with that jump gives 89,401.44 μs barycentric. At the header site and start time Astropy gives a barycentric radial velocity correction of +15.00 km/s. Divide the barycentric period by $1+v/c$. This ignores recovery and timing noise. Measure phase and refine the period on pilot intensity alone.

The header reports CHAN_DM=67.97 pc cm⁻³. [Hobbs et al.](https://arxiv.org/abs/1911.00656) describe coherent correction **within channels**. Relative delays between channels still need correction. Test the predicted sweep and its sign on intensity before relying on it. Because 1.5–4 GHz spans more than one rotation in dispersion delay, a few short raw strips can sample many pulse longitudes after folding. Four 8 ms strips cost 53.25 MB.

One economical starting band is channels 214–217 at 2316, 2308, 2300 and 2292 MHz. The predicted arrivals relative to the first channel are 0, 365.09, 734.00 and 1,106.77 μs later. All four pass the first-row metadata checks. A 3 ms intrinsic window across those frequencies needs 4,107 contiguous raw samples per rotation. Even with the interleaved full band, 64 rotations cost 437.38 MB plus row metadata. The 1 μs grid oversamples the historical microstructure widths. Scattering, residual dispersion and signal-to-noise limit usable resolution.
