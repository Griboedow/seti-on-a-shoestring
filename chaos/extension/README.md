# A second sample of 14 multiplanet systems

**None of the six testable predictions repeated under the fixed rules.** Of the 14 [predictions](forecasts.csv), five others had fewer than 120 usable frequency and delay combinations, and three lost the predicted combination itself. These eight observations are inconclusive. The [validation table](validation.csv) separates all three outcomes.

GJ 180 (HIP 22762) illustrates why the two ranks matter. At 1,484.07 MHz and a delay of 11.185 ms the [later target scores](held_out_scores.csv) were +0.0055 and +0.0029. Both beat their comparisons, which scored −0.1115 and −0.0244. The predicted cell ranked **seventh for target power covariance and tenth for contrast** among 128. Both ranks had to be first. The large difference owed much to negative comparison scores.

We [injected](injections.csv) changing pairs from the pilot's tent map at one local rms into the measured target envelopes. The full search [recovered](sensitivity.csv) **178 of 192 eligible placements (92.7%)** and **178 of 448 overall (39.7%)**. No unrelated winning cell passed in these trials. All eight inconclusive fields had insufficient validation coverage for every injection. The trials share measured backgrounds and assume an exact clock and a resolved envelope. They give no transmitter power limit.

## What was observed

The [schedule](schedule.csv) includes 34 planets around 14 stars in the [NASA Exoplanet Archive cross-match](../../carriers/catalogue.json). The [observing log](../../network/scans.csv) supplies three visits per star, each followed by a different comparison direction 1.77–6.77° away. None of the 56 pointing names overlaps the pilot. Some observations share a run, and all use the same telescope. Multiple planets suggest possible endpoints for an in-system link. The observations need not coincide with a beam crossing Earth.

We took four 2,048-sample windows per scan from [Breakthrough Listen's Green Bank archive](https://seti.berkeley.edu/opendata/), in the [survey by Enriquez et al.](https://arxiv.org/abs/1709.03491). At 349.53 µs per sample this gives **2.863 seconds per scan** and 120.259 seconds on target overall, before masking. The first target and comparison determine one [frequency tile and delay](forecasts.csv) per star. We [froze those predictions](lock.json) before scoring the two remaining pairs. The [protocol](protocol.md) keeps the pilot's cuts. A recurrence could also be terrestrial or a conventional repeated waveform.

## Reproduce

Run `python verify.py` here to check the schedule, hashes, decision rules and injection totals offline. For a full replay use the repository environment and run these in order.

```sh
python run.py fetch
python run.py discover
python run.py validate
python run.py inject
```

The [archive index](archive.csv) records upstream URLs and provider MD5 values. Range reads only retrieve the required chunks. The [manifest](manifest.csv) gives a separate SHA-256 for each local array. The raw sample cache stays under `scratch/`. To refresh the archive index separately, run `python select_hosts.py` before fetching and compare the regenerated index to the saved one.
