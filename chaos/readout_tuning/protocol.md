# Does a separately tuned carrier reduce readout errors?

## What is already known

[Zhang et al., Nature Communications (2025)](https://doi.org/10.1038/s41467-025-65550-0) drove a graphene mechanical resonator with 4-QAM electrical signals and read its motion optically. They report the shift of a minimum in reciprocal error vector magnitude (ε) with drive level, a bit error peak, lower minimum error at stronger drive, and better performance at lower symbol rate. They model both linear filtering and nonlinear distortion. [Hudlička et al.](https://doi.org/10.1109/ICP.2016.7510025) explored error estimates from EVM under different impairments. The [pumped resonator comparison](../gated_pump/README.md) measured separation of phase branches, without a digital payload.

The new comparison selects carrier frequencies from measured constellation quality **before** reading the scoring table. Can a power-dependent choice beat one carrier selected using the same measurements and the same four drive levels? The source paper and repository search revealed no matching rule and threshold. The power dependence reported in the paper motivates this test. No fit of an EVM-to-BER formula is needed.

This reuses public figure data, without claiming an independent experimental replication. The publication, filenames, column definitions and frequency grids are known. An earlier inventory printed the first 58 bytes of BER files (at most the first two rows). Exclude those two frequencies from every candidate and neighbor set. No tuning curves or remaining bit error values were scored. Freeze this plan and code, save the selected frequencies, then open the scoring columns.

## Paired data

Use the [authors' ZIP](https://zenodo.org/records/17150504/files/data_repository.zip?download=1) (MD5 4ce757e160662883b90d231b52bb6788). Keep measured ε in dB and vector length L in mV from columns 2 and 4 of Figs. 2 and 3. Use **only measured bit error ratios** (BER) in column 2 of Fig. 4b–f for evaluation. Ignore all calculated series, including BER in Figs. 2–3. Gate bias is 13 V throughout. The four matched levels are −31, −28, −25 and −22 dBm at 0.5 and 1 MBd. The −34 dBm trace has no quality calibration or matched 1 MBd file. Do not mix in Fig. 4h–i, measured under noisier conditions.

Use integer 100 kHz ticks. The shared support after excluding two prefix rows is 54.7–57.5 MHz. Use centers 54.8–57.4 MHz inclusive. All comparisons charge an equal mixture of the center frequency and each of its two immediate neighbors (±100 kHz). This is a declared tolerance model, not measured jitter or independent replicates. No interpolation or out-of-range estimates.

## Tuning and prediction

At each symbol rate, average the three measured ε values in dB per candidate center and level. The adaptive rule takes the maximum separately at each level. The fixed rule maximizes the mean of the same four scores. Resolve all ties toward the lowest frequency. These rules both use the same calibration information. They assume the rate and programmed power are known, with no price assigned to changing frequency or synchronizing a receiver.

For each selected carrier average the three measured BER values arithmetically. Give each drive level equal weight. Predict that at **each rate** the adaptive choice will lower mean BER across the two strongest drives by at least 25% relative to the fixed choice and increase the four-level mean BER by no more than 10%. Require a positive fixed high-drive BER and both criteria at both rates. Lower means fewer expected errors per transmitted bit under the stipulated mixture. The four strong-drive comparisons and the eight total cells are not independent statistical trials.

## Checks and boundaries

* Evaluate the same frozen choices at exact center and worst of the three offsets. Also transfer tuning from the other rate without rescaling. Report how many individual cells improve, tie and worsen.
* Report an ordinary rule selecting the largest measured mean L at each level, and the single carrier picked by ε only at −31 dBm. For diagnostics only, minimize measured BER directly under both fixed and level-specific rules on the shared grid. These are retrospective lower envelopes. Also report the strongest per-level hindsight results over each file's own eligible grid to check the restricted frequency span.
* Cross-check input grids, signs, units and extrema with independent parsing and arithmetic. Retain the selected frequencies and measured values needed for a compact offline audit, plus source hashes and attribution. A complete raw replay should be possible without any fitted parameters. No extra data are required from the authors.
* Each BER point is one reported 15 s record. The calibration and score are different published observables from the same apparatus. The archive does not establish statistical independence, repetition, matched noise realizations, a complete time-ordered input/output bit stream or confidence intervals. Use descriptive comparisons only.
* [Methods, Eqs. 12–14](https://pmc.ncbi.nlm.nih.gov/articles/PMC12714777/) define the gate drive as a **50 Ω equivalent** for the standing-wave voltage. Reflection is near unity. This is roughly 6 dB above incident RF power and cannot be interpreted as absorbed mechanical work. About 3 μW of optical light probes displacement. It is not a parametric energy source. Report these resources separately. No wall-power, chaotic encoding, or superiority to an equally driven linear device follows from this test.
