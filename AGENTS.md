# Research practice

- Search other stars and their systems using open data. Keep project files and caches on D: when available.
- Apply the prior-work check below before starting or delegating a search, before every deeper follow-up on a known lead and before recommending outreach.
- Prioritize likely detections, broad coverage and independent checks. Record the prediction before examining validation data. Check sensitivity and ordinary explanations.
- Keep the README short. Add one line to RESULTS.md per result. Put details beside the code. Write GitHub content in concise English.
- Land completed, verified work in `main`, including negative results. The [site publisher](https://github.com/Griboedow/griboedow.github.io/actions/workflows/publish.yml) checks `main` every three hours. After publication, run `python reproducibility/publication.py README.md RESULTS.md` with the new report paths appended to verify the live revisions.

## Prior-work check

1. Write down the exact claim. Search by object aliases, coordinates, instrument and effect. Read the closest primary papers, catalog flags from the relevant releases, public analyses and earlier work here, including [skipped searches](SKIPPED.md). Check what they actually measured and what they left open.
2. **Known result** — cite the original source at the point of use, add one linked line to SKIPPED.md if missing and stop that branch. Do not repackage a repeat as a discovery or contact researchers about it.
3. **Unclear overlap** — record the gap and resolve it before deeper analysis. A failed search or an empty catalog match cannot establish priority.
4. **Distinct prediction** — before opening validation data, record the date, aliases and sources checked, closest result, remaining question and the measurement that could change the conclusion in the study plan. A new reduction of the same observations needs a specific discriminating test. Mark it as a reanalysis.

Before proposing contact, check that the result materially advances the closest work, survives relevant artifact and sensitivity checks, and leaves a concrete question for that recipient. If any part is missing, keep the evidence and caveats here. See [two worked examples](review/precedents.md). Sending a message requires explicit user authorization.
