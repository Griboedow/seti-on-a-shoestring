# Can a receiver find a six-frame word boundary without a pilot?

[MV Lyrae](https://arxiv.org/abs/1201.0759) shows an ordinary relation between fluctuation amplitude and flux in accretion light. [Scaringi](https://arxiv.org/abs/1311.6814) models its broadband variability. A [fixed-duty shutter](../sample_gate/repetition.md) could use these fluctuations to carry a simulated bit, with >80% classification by a simple energy comparison in two earlier visits. The most useful feature might be unequal changes over short and long intervals. There is no requirement for chaos.

[Gardner's work on cyclostationarity](https://doi.org/10.1016/0165-1684(86)90092-7) motivates looking for periodic relations of fluctuations when an average pulse or preferred sign is absent. The new prediction is that the **two ends of a six-frame word favor the same bit**, even if successive bits are fair and unrelated. Test it in disjoint portions of the same observations. This search selects one clock, six [Kepler short cadences](https://doi.org/10.1088/2041-8205/713/2/L160), about 353 s. It is defined on a spacecraft grid and is unusually vulnerable to instrumentation, including harmonics of the 30-short-cadence readout cycle. A source at a fixed barycentric period need not stay on that grid. [Kepler Data Characteristics Handbook](https://ntrs.nasa.gov/citations/20170008454).

## Frozen sample

Use the [previously fetched monthly products](../reference_prediction/sample.csv) for MV Lyr (8153411), V1504 Cyg (7446357) and V344 Lyr (7659570) at the same three epochs. The latter two are controls for shared effects. Skip exactly the 8,192 rows already used in each. Retain the cadence index of every row. Mask nonzero SAP_QUALITY, nonfinite TIME, and nonpositive or nonfinite SAP_FLUX or PDCSAP_FLUX for both reductions. Check consecutive CADENCENO and file digests. No imputation. Analyze SAP as primary, corrected flux as a consistency check on the same photons.

## Boundary statistic

For each six consecutive intensities compute the five squared log increments e₀,…,e₄. For a pair of energies put r(a,b) = (a−b)/(a+b), with 0 for 0/0. Use

    S = r(e₀,e₁) × r(e₄,e₃)

Both factors should prefer the same sign for alternating spacings 3,1,3,1,3 or 1,3,1,3,1. The disjoint triples avoid sharing a measurement across the two factors. A wrong alignment can include a neighboring word or a transition across words. Offset by one is an important competitor. Correlated noise can give a phase-independent nonzero mean.

Start on the first output cadence divisible by six, form nonoverlapping 360-output chunks, drop the remainder. For each of the 59 starting groups spaced six apart in a chunk require all 11 outputs spanning all six offsets. Thus every phase has the same exposure. Keep each chunk with ≥30 groups. Require ≥30 chunks per visit per reduction. Average S per phase over groups per chunk, subtract the mean of the six values in that chunk, then average the resulting vectors with equal chunk weights.

Select the largest of the six SAP coordinates in A, taking the earliest on ties. Require the same maximum in each reduction of all three months. Use 999 random controls per visit, independently rolling each chunk's six coordinates by a uniform offset, with identical rolls in both reductions. Use the maximum over six for A and the A-selected coordinate for B and C. Require upper rank (1 + controls ≥ result)/1,000 ≤0.01 in all six evaluations. Also report the ranking against the six-way maximum in every month to expose signals with another phase. Veto a candidate if either comparison star gives ≤0.01 for the target coordinate in SAP in both B and C. Rolls test stable alignment conditional on the chunks, not a universal model of accretion noise. No claim about unknown frequencies or deleted words.

## Sensitivity before viewing the sky result

Use MV Lyr in each month, starting at the first **native** cadence divisible by 12 after the cut. For each output take two successive measured exposures, invalid if either is masked. At contrast c transmit (1+c)/2 of the chosen value plus (1−c)/2 of the other. The output clock in this benchmark is twice as long as in the actual scan. The unresolved half-exposures of Kepler cannot be recovered. The benchmark tests algorithm sensitivity on actual fluctuations at an accessible neighboring scale. It cannot calibrate transmission depth in the unobserved light before coaddition.

Generate 24 independent messages with phases cycling through 0–5 four times. Choose independent fair bits even for missing words. Apply 010101 for bit zero and 101010 for one at c = 1, 0.5 and 0.25. Controls at full contrast are 000000 / 111111, independent choices in each frame, and the same alternating encoder with the word phase reset independently per 360 outputs. Include c=0. Use the same scan and rank rules with no external star veto. Report A acquisition, transfer of the true phase to B and C, the complete three-visit decision and accuracy of the simple gap energy decoder at known boundaries. Require ≥20/24 complete exact recoveries for useful clock sensitivity and ≤1/24 blind positives per control for specificity. Count a blind positive even if the acquired phase is wrong. The constant-pattern control has a boundary too. Its effect on this statistic is an empirical question.

All messages and rolls use NumPy PCG64 with fixed keys in the pinned script. The trials recycle three measured backgrounds. These are engineering checks, not independent samples of sky prevalence. A shutter in the detector with the same timing on the same input produces exactly the same signal as an external selector under this model.
