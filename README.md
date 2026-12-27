# SETI on a Shoestring

We take an optimistic view of the Fermi paradox. If technological life is common, what have we missed? We search public observations of **other stars and their planetary systems** for clues in places people may have overlooked, using methods they may never have tried.

[Independent telescopes](outside/README.md) · [LHS 1817 and HD 139139](pair/README.md) · [Five follow-ups](five/README.md) · [Candidate review](review/README.md) · [Results by question](RESULTS.md) · [Ideas](IDEAS.md) · [Searches we skipped](SKIPPED.md) · [Earlier work](ARCHIVE.md)

**No confirmed technosignature.** Our strongest open question concerns [LHS 1817](LHS1817.md), a binary outside the original quality cuts. Its 2010 infrared variations fit the 7.44-hour orbit, though other periods also fit. The variation weakened and [mean brightness fell by 4–5%](floor/findings.md) at 4.6 µm. A [weak trace at the old phase](five/remnant/findings.md) survived a check against nearby stars. Stellar activity and [thermal emission](radiance/findings.md) remain possible.

## How we search

We let AI suggest connections, check prior work and skip duplicate searches. We favor tests that cover many systems and can predict a measurement in independent data. We publish failed predictions and measure which simulated signals the search could recover.

For example, one radio line predicted another **61 MHz away**. The second line landed on the predicted channel in all six scans, including three pointed at other stars. That gave us a way to identify [interference](ridges/findings.md).

## Reproduce a test

Start with the linked report and its data. Run scripts from their study directory in an isolated [Python environment](requirements.txt). Archive downloads can be large. Original data terms apply. Run `python reproducibility/verify.py` to check the archived inputs and [exact script revisions](reproducibility/frozen_inputs.py) accepted for replay.

Plans document the order of our work. The initial local commits were prepared for publication with a GitHub email alias and two source catalogs excluded. Their order and timestamps were preserved.
