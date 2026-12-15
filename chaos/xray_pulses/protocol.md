# Frozen test of a four-spin code

Training used the A photon lists, including trial injections. Their high-state apparent periods were near 1.237 and 4.785 seconds. The latter was close to the short-period edge of an initial grid centred on 4.798 s. We moved its centre to 4.794 s on A. The seven visits and stage order are in [selection.csv](selection.csv). The local [lock](lock.json) binds the reduction, test, A data products and [selection receipt](selection.json) before the other visits are retrieved. These checks constrain our procedure but provide no external timestamp.

## Local clock and windows

Use NICER merged cleaned events with 100 ≤ PI < 1000, approximately 1–10 keV. Apply each TIMEZERO. Use spacecraft TT, retaining only full spins. Split each good time interval of at least 36 nominal spins into the fewest equal parts no longer than 160 nominal spins. Fit a separate apparent frequency per block by the maximum summed power of harmonics 1–4 on a grid of 121 frequencies within ±0.3% of 1/1.2377 Hz or 1/4.794 Hz. Bin at 128 samples per nominal spin for the search. No ephemeris, barycentric correction or inter-block phase connection is assumed.

Choose the brightest 16 consecutive bins of a 64-bin average fold as the peak, centre it at phase 0.25, and save 16 bins per rotation for each detector parity. Reject frequency grid endpoints. Each half must have >25% of photons in the selected quarter and binned four-harmonic Z² ≥50 (a quality cut after searching). This is an averaged, shared clock. Detector groups have separate events but share the beam, pointing, environment and clock fit.

## Prediction and decision

For a fixed four-spin frame the two symbols dim the peak on spins 1 and 4 or 2 and 3. Random sign changes should coexist with a stable frame in each block. Let y be log(peak+0.5) minus log(outside+0.5). For each offset 0–3 use n = floor((spins−3)/4) full words. Within each word compute a = (y1−y2−y3+y4)/4. Score Q is the sum of a² divided by the sum of within-word population variances. It measures the fraction of demeaned variation aligned with this contrast.

Select the largest Q in even detector IDs. Use the same offset for odd IDs. Retain the strongest remaining odd Q, plus the best Q at **any** offset for odd log(antipode+0.5) minus log(other half+0.5), excluding the peak entirely. Weight each block by n. A passing visit requires at least 64 words and all of the following.

* Odd Q ≥0.50 and at least 0.05 above both controls.
* Symbol sign agreement ≥70% between detector halves.
* Odd positive fraction and within-block switch rate each in [0.25, 0.75]. Mean absolute block sign imbalance ≤0.50 to reject fixed clocks after a frame reset.

Require every later visit for a star to pass. Stars with any later visit below 64 words are unassessable. The statistic is minimum odd Q across later visits, calibrated against the maximum of those minima across eligible stars. Use 399 independent draws per visit with shared Fourier phases across the three series within each block, preserving their spectra and cross spectra. Also use 399 joint permutations of intact spin rows, preserving their instantaneous distribution. Repeat all offset choices. Require family-level plus-one upper-tail ranks ≤0.01 under **both** controls. Only the phase control preserves temporal power. Neither assumes a full physical model of nonstationary accretion.

## Sensitivity

In 32 draws per later visit and depth (2, 5, 10, 20 and 40%), independently randomize frame alignment per block and symbol signs. Binomially thin the chosen peak photons. Record blind offset recovery, visit cuts and known-frame bit error for pooled log peak/outside, log peak alone and log total. Also thin the entire rotation at depth times the original block peak share, for equal expected photon loss over random words. Compare to the same peak code on a fixed profile with each spin's observed detector totals, and on a stationary Poisson template of the block. Simulate repeated identical and alternating signs at 40% depth as simple periodic impostors. Loss summaries weight blocks by word count.

These are conditional tests after clock and gate selection. They do not model re-acquisition under modulation, dead-time changes, or unattenuated backgrounds. Passing a visit is weaker than passing the complete multi-visit test. No result here implies a specific transmitter, information content, intrinsic chaos or energy budget.

