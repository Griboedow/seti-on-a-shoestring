# Searching for overlooked signatures of technology

This is a time-bounded, exploratory analysis of public observations. The motivating hypothesis is that a search optimized for a persistent beacon may miss infrastructure, short transmissions, shared standards or controlled dynamics. Each hypothesis must make predictions that can fail. A small p-value is never a probability of technological origin.

The 24-hour study window runs from 2026-12-15 00:30:58 UTC through 2026-12-16 00:30:58 UTC. Preliminary analyses started at about 00:16 UTC. This is a local Git repository. The tables and scripts record both successful checks and failed predictions.

## Field notes

- [Radio line families](radio/) follows intermittent lines in the moving reference frame of 3I/ATLAS and compares harmonics across simultaneous MeerKAT beams.
- [Common carriers](network/) compares intermittent GBT hits across stars after correcting for observer and stellar motion.
- [Radio packets](bursts/) looks for shared, redshift-invariant timing and spectral structure in CHIME/FRB Catalog 2.
- [Transits](transits/) tests repeatable changes in occultation depth at independent Kepler stars.
- [Infrared](infrared/) tests whether moving red objects have a thermal spectrum across independent bands.
- [Orbital dynamics](dynamics/) looks for evidence of a restoring acceleration and checks predictions on omitted observations.

## Reproduction

Use an isolated Python environment. Install the packages in [requirements.txt](requirements.txt) and run each study from its own directory. Large source archives are kept out of Git. The individual study directories document how to fetch them and which observables were used. A table of hits is already the output of an instrument and a detection algorithm. No result here rules out signals lost earlier in that process.

## Evidence standard

Preserve the initial selection, assess the strongest match over the entire search, and use data outside the selection wherever possible. Compare to natural astrophysical processes, instrumental behavior, observing cadence and human technology. A technical-looking pattern without celestial localization is insufficient. Report the scope of each negative result, including missing observations and underpowered checks.

