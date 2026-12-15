# Why did one ordering look good?

Gaia EDR3 6897435796240877312 failed the W4 amplitude criterion. Its [shuffle rank](validation.csv) was 0.00232 for nine scans. We noticed four samples near detector row 286 and five near row 54. These groups also differ in time. [WISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4d.html) documents spatial variation in the detector response. We found no published analysis of this source.

Enumerate all 9! permutations and all 4! × 5! permutations preserving the two strips. Compare the observed excursion with the prediction. Check the same scans within 0.18° using position-matched neighbours with ≥3 scans on each strip. Measure the median offset after subtracting each neighbour's own baseline. This retrospective diagnostic cannot promote a failed forecast.
