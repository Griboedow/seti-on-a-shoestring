# SETI on a Shoestring

We take an optimistic view of the Fermi paradox. Life may be common, and technological civilizations may leave traces we can already observe. If so, why have decades of searching turned up no confirmed signal? Our working hypothesis is that we may have overlooked something in **where we look, how we look, or what we count as a signal**.

We try to search in places others may have missed and in ways they may not have tried. Sometimes that means asking a new question of familiar data. What would we see if a civilization never sent us a message? Could two faint radio lines reveal a shared clock? Could a source beyond the planets be following the Sun’s gravitational focus as a nearby star moves across the sky?

We use public observations and let AI suggest unusual connections. Each idea has to predict something we can check in other observations. We publish the code, the strongest leads and the tests that ruled them out. We welcome pointers to earlier work on any of these ideas.

**No candidate has established an extraterrestrial technology or an independent detection of life.** The 24-hour study runs from 2026-12-15 00:30:58 UTC through 2026-12-16 00:30:58 UTC. The first exploratory checks started around 00:16 UTC. The initial local commits were prepared for public sharing with a GitHub email alias and two source catalogs excluded. Their order and timestamps were preserved. Design notes are internal records, not independent preregistrations.

## Start with a prediction

Two fast radio bursts had very similar timing and frequency patterns. A fourth gap made a natural test. One burst waited 12.59 milliseconds, the other 7.77. [See the measured data, controls and failed prediction](bursts/findings.md).

![Measured CHIME data and the intervals that cease to agree](bursts/comparison.png)

## What we have tested

| Question | Strongest check so far |
|---|---|
| [Are two drifting radio lines tied to one clock?](multiplets/findings.md) | The clock inferred at HIP 4845 predicted 12, 13 and 11 harmonics while the telescope pointed elsewhere. |
| [Do 510 stars share a carrier in their own rest frames?](network/findings.md) | The six-star peak falls inside an attenuated band and is unexceptional after velocity permutations and search correction. |
| [Does a radio line follow 3I/ATLAS?](radio/findings.md) | The drift prediction failed. Related harmonics also appear across all 64 beams of comparison scans. |
| [Do stellar flares trigger a delayed repeat of their own waveform?](echoes/findings.md) | Seven TESS fields had enough flares for a two-epoch test. No selected delay reproduced. Sensitivity to weak copies was low. |
| [Do unrelated planets share a transit-depth sequence?](transits/findings.md) | The winning sequence failed independent extraction from Kepler photometry. |
| [Can a nearby moving infrared source mimic a radiator?](infrared/findings.md) | An excellent WISE match was 128 times brighter than predicted at J. Another 21 objects needed better short-wave data. |
| [Do both members of a wide binary have excess heat?](twins/findings.md) | None of 390 systems passed both cuts on both stars. |
| [What produced the excess near the companion of HD 202410?](companion/findings.md) | A known neighbour probably cannot explain it all. Ten exposures span only 0.86 days, and dust or a closer background source remain plausible. |
| [Do small bodies correct their orbits?](dynamics/findings.md) | We saw no population preference for restoring acceleration. |
| [Did 2013 XY20 change course?](xy20/README.md) | Four archival images and a smooth acceleration model show how the apparent discrepancy depends on the orbit fit. |
| [Does the proposed sulfur signature on K2-18 b repeat?](atmospheres/findings.md) | Two more JWST transits reproduce a broad feature explained by an atmosphere containing methane. The more distinctive DMS signature fails the multi-band check. |

## Ongoing tests

- [Solar focal lines](lens/protocol.md) tests predicted WISE tracks in 36 nearby directions over 552 observing epochs.
- [Short-wave spectra](spherex/protocol.md) uses SPHEREx DR1 to check the 21 unresolved infrared candidates and 12 comparison objects.
- [Weak burst companions](postcursors/protocol.md) tests for small delayed copies of apparently single pulses, separating discovery and validation by source.

## Reproduction

Use an isolated Python environment. Install the packages in [requirements.txt](requirements.txt) and run each study from its own directory. Start with its findings or protocol. Most results can be inspected without downloading the large archives. Fetching the full Green Bank hit table alone transfers about 10.77 GB. The cited surveys retain their own attribution and data-use terms. A table of hits is already the output of an instrument and a detection algorithm. No result here rules out signals lost earlier in that process.

## Evidence standard

Preserve the initial selection, assess the strongest match over the entire search, and use data outside the selection wherever possible. Compare to natural astrophysical processes, instrumental behavior, observing cadence and human technology. A technical-looking pattern without celestial localization is insufficient. Report the scope of each negative result, including missing observations and underpowered checks.

