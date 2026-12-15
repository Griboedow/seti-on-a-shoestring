# Fixed sample for a return map of bright peaks

Use all 28 groups of six Green Bank pointings on 20 stars from the [pilot](../archive.csv) and [multiplanet list](../extension/archive.csv). Retain the first visit and its comparison as training, using original blocks 64, 160, 256, 352. Retrieve four previously unused 2,048-sample blocks per subsequent scan from the [public archive](https://seti.berkeley.edu/opendata/), numbered **100, 172, 244, 316**. Check disjointness against previous manifests. Keep original channels 1,024 to 1,535 of the high-time files from the [Green Bank survey](https://arxiv.org/abs/1709.03491).

Download only raw samples and metadata before freezing the training results and receiver. No substitution of later times based on measured statistics. The follow-up has new windows in the same pointings, dates and instrument. Report missing scans or insufficient coverage.
