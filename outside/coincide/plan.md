# Did the later infrared scans coincide with optical measurements of LHS 1817?

[Winters et al.](https://arxiv.org/abs/2004.11225) describe the binary and
[O’Brien et al.](https://arxiv.org/abs/2607.11320) identify its white dwarf.
[Redlight](../../redlight/findings.md) established the 2010 MEarth gap and
measured later annual waves. [Tides](../../tides/findings.md) already reports
no TESS overlap for a different W2 selection. [The V analysis](../ground/findings.md)
tested phase. Here we count individual later optical coincidences, without
repeating the 2010 test or examining the brightness of matched points.

* Use only the 289 NEOWISE means from [the accepted scans](../../floor/target.csv).
  Convert MJD UTC to BJD TDB with Earth's projected barycentric position.
* Compare [MEarth DR11](../../redlight/manifest.csv) telescopes 2 and 6
  in calendar 2014–16, both all timestamps and the redlight cuts. Use
  archived BJD and exposure lengths. Compare all [ASAS-SN V epochs](../ground/lhs_v.csv)
  using the same HJD conversion as the ground analysis. Check the five
  [TESS sector bounds](../../tides/sectors.csv) as continuous coverage,
  inspecting actual cadences if any scan lies within one day.
* Count unique infrared scans and pairs within 15 min, 1 h and 1 day.
  A near match is only a prospect. Check individual [frame times](../../phase/neowise.csv)
  for close matches. Require overlapping integration windows for nominal
  simultaneity, allowing for clock uncertainty before interpreting a match.
  A scan mean is not itself an exposure. Report unresolved cases and
  coincident telescope sampling. No inference about brightness or origin.
