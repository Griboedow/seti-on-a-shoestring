# Instrument and replay checks

## Physical interpretation

The alternating schedules emphasize differences over three ticks in different positions within the word. At 10 s the ratio of mean squared log changes over three ticks to those over one was 1.45 in B and 1.29 in C. At 80 s the ratios grew to 3.62 and 3.17. The predicted measurement variance from the published errors amounted to about 50% and 15% of the one-tick changes at 10 s, falling to 4.7% and 2.5% at 80 s. These estimates assume independent errors. The contrast between the two lags improves as the integration grows, but residual correlations remain at 120 s. There is no measured upper cutoff in the tested range.

The mean accuracy on fixed disjoint starts at 80 s was 68.8% and 78.1%. At 60 s, closer to the [earlier Kepler comparison](../sample_gate/repetition.md), it was 83.8% and 80.4% on 21 and 23 starts. Each start represents two counterfactual words on the same recorded light. These small samples, dependence on alignment and selection by early exposures limit any inference about reliability.

| 80 s test or control | B | C |
|---|---:|---:|
| Alternate the half-frame choices | 79.0% | 75.4% |
| Repeat one choice six times | 50.3% | 49.4% |
| Classify using total energy alone | 50.8% | 50.8% |
| Add one more draw of the reported errors | 78.4% | 75.0% |
| Additional Poisson detector, full background and read noise | 78.8% | 75.1% |

The simulated extra detector treats the measured, corrected rate as its conditional intensity. The assumed read noise is three counts RMS per full frame. This tests tolerance to a further measurement stage. The OM is a photon-counting device and the archived rates already include measurement errors. The background column is constant within each exposure, as expected from the [OM imaging-window estimate](https://heasarc.gsfc.nasa.gov/docs/xmm/sas/21.0/doc/omlcbuild/node3.html). Passing only the archived background or using identical mixtures gives 50% by construction. The steady sky contribution from both halves had no effect on the 80 s decisions. The data do not provide an independent time-resolved background veto.

## Post-result audit

The [thirteen separate exposure products](headers.csv) reproduce the merged time grid, net rates, errors, backgrounds and background errors exactly. Their primary headers flag possible modulo-8 corruption in S006–013 and give zero for S014–018. The [instrument guide](https://heasarc.gsfc.nasa.gov/docs/xmm/sl/om/fast/sas_gui.html) describes a spatial artifact of event centroiding. The flag does not imply a temporal period of eight samples. The separate files share the same underlying observations. Neither a real change in accretion behavior nor an instrumental effect can be isolated from this chronological split. We kept every exposure and the original duration choice.

## Reproduction

Run commands in this directory. The offline checks require Python, NumPy and pandas.

- `python verify.py` checks the protocol and decision digests, reproduces the full comparison and all 64 perturbation replays, and independently decodes every exposure and width using cumulative sums. It also checks masking with deliberately dropped bins.
- With requests and Astropy installed, run `python run.py select`, `python run.py confirm`, and `python audit.py --fetch` to populate the ignored local cache. Then `python verify.py --cache` also compares all 14 FITS products to the saved measurements and header audit.
- `python plot.py` redraws the figure with Matplotlib. The response arrays in A.npz, B.npz and C.npz are keyed by EXPID. Each holds spacecraft TT seconds from MJD 50814, then RATE, ERROR, BACKV and BACKE multiplied by ten to obtain count equivalents for a native bin.

The original run wrote [the design lock](plan.json) with `python run.py freeze`, [the selection lock](choice_lock.json) after processing A alone, then [the result receipt](receipt.json) on B and C. These hashes detect changes but are not an external timestamp. [The later audit](audit_lock.json) records the supplementary checks separately.
