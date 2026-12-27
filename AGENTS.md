# Research practice

- Search other stars and their systems using open data. Keep project files and caches on D: when available.
- Before any new hypothesis test, search the literature, existing analyses and this repository. Skip duplicates. Add one line and a primary link to SKIPPED.md. For a distinct test, cite the closest work and name the new prediction.
- Prioritize likely detections, broad coverage and independent checks. Record the prediction before examining validation data. Check sensitivity and ordinary explanations.
- Keep the README short. Add one line to RESULTS.md per result. Put details beside the code. Write GitHub content in concise English.
- Land completed, verified work in `main`, including negative results. The [site publisher](https://github.com/Griboedow/griboedow.github.io/actions/workflows/publish.yml) checks `main` every three hours. After publication, run `python reproducibility/publication.py README.md RESULTS.md` with the new report paths appended to verify the live revisions.
