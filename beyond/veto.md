# Why did HIP 21090 fail?

One of 200 catalogue predictions matched the drift. Its hypothetical recipient is [Wolf 1061](https://simbad.u-strasbg.fr/simbad/sim-basic?Ident=Wolf+1061). The line was 2,087 Hz from the forecast. Another pointing had a line only **232 Hz** away, inside our 600 Hz veto.

We found no published analysis of this match. The [earlier drift test](../ridges/findings.md) studied different candidates. Check what triggered the veto. This cannot turn a failed test into a detection.

- Extract the target scan and its ten comparison scans. Project the catalogue start frequency and drift as a straight line. Also predict a barycentrically stable track through the same starting frequency using the target direction for every scan.
- Compare each path with 4,095 translations. Require excess in other directions at rank ×20 ≤0.05 for a repeated track. Measure frequency error and apparent width. A different nearby line alone cannot establish a common source.
