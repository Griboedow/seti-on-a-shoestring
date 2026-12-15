# Can one pulse interval predict the next?

**No sequence matched the two timing branches.** We examined 168 Green Bank scans grouped into 28 alternating target and comparison sequences for 20 stars. In 266 target windows within individual frequency tiles we found at least 14 peaks, enough to test the rule. All failed. The comparison directions contained 331 such windows and also yielded no match. Threshold crossings can arise from noise or interference. We have no evidence that these peaks come from the stars.

## When timing could help

If brightness fades but pulses stay detectable, the time between arrivals can carry information. [Rulkov and colleagues](https://arxiv.org/abs/nlin/0211019) demonstrated this over a terrestrial laser path with 10–25 µs spacings. The Green Bank samples here integrate for 349.53 µs. We looked for a slower radio analogue, using five possible base intervals and spacings from 5.59 to 44.74 ms. At a given preceding spacing the next one has two predicted values, separated by 1.68–6.71 ms depending on scale. An ordinary programmed sequence could mimic this rule.

The [protocol](protocol.md) fixes a folded relation, checks both branches and both slopes, and requires more matches than 99 random reorderings of the same spacings. A candidate must repeat at the same time scale in the same 5.86 MHz tile on two later visits. A missing pulse combines intervals. An extra peak splits them. Either can spoil several transitions. [Dispersion](../geometry/README.md) or scattering can broaden the peaks. The search applies no correction for either effect.

## Observations

The [pilot](../archive.csv) and [extension](../extension/archive.csv) provided four disjoint 0.716-second windows per scan across 32 frequency tiles. These are the same intensity data used for the earlier paired-envelope test. The windows span about 240.5 seconds on target plus equal control time, before masking. Each window is counted once per usable tile in this table.

| Observation | Usable window–tile combinations | Peaks | At least 14 peaks | Matched |
|---|---:|---:|---:|---:|
| [First visits](discovery.csv), target | 3,421 | 7,741 | 82 | 0 |
| First visits, comparison | 3,393 | 8,874 | 144 | 0 |
| [Later visits](later.csv), target | 6,830 | 14,997 | 184 | 0 |
| Later visits, comparison | 6,858 | 15,327 | 187 | 0 |

None of the 28 first visits produced a [forecast](forecasts.csv). The [later scans](validation.csv) supply a separate diagnostic sample, with no selected candidate to validate. Across all six scans, 756 of 896 sequence–tile combinations met the coverage rule. Every target had some coverage. Eighteen had a target window with enough peaks to test.

## What survived the search?

We added individual pulses to the measured, normalized intensity after channel masking. The search had to identify both the frequency tile and time scale and pass both later visits. Each condition used 280 placements, including 44 lost to coverage. Simulated peak heights use the original window rms. These are [conditional recovery trials](injections.csv) on the same backgrounds, with no conversion to emitted power.

| Added train | Peak height | Recovered among covered placements | Recovered among all attempts |
|---|---:|---:|---:|
| Two timing branches | 4.5 rms | 0 / 236 | 0 / 280 |
| Two timing branches | 6 rms | 198 / 236 | 198 / 280 |
| Two timing branches | 8 rms | 202 / 236 | 202 / 280 |
| Reordered spacings | 8 rms | 0 / 236 | 0 / 280 |
| Jittered periodic pulses | 8 rms | 0 / 236 | 0 / 280 |
| Two branches in both directions | 8 rms | 0 / 236 | 0 / 280 |

Two useful backgrounds were **HIP 62207 and HIP 78459**. Neither yielded a real target window with 14 peaks. Each recovered all ten trials at 6 rms. The same test on HIP 114622 varied from three to ten recoveries per ten placements across observation dates. The short windows leave intermittent signals largely untested. The simulations assume the timing law, resolved one-sample peaks and a transmitted scale on our grid.

## Replay

Run `python verify.py` here for offline file, decision and synthetic timing checks. To replay from raw archive slices, follow the download instructions for the [pilot](../findings.md) and [extension](../extension/README.md). The [source](screen.py) verifies the parent manifests and reconstructs the quantization-aware tiles. [Recovery](recovery.py) can reuse cached reductions after checking their digests.

```sh
python screen.py discover
python screen.py validate
python recovery.py
python verify.py
```

The [lock](lock.json) records the first scans, protocol, analysis code and upstream manifest hashes before scoring subsequent visits. It has no external timestamp.
