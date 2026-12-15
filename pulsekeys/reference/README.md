# Can a machine send the key along with the message?

**No qualifying signal appeared in 657 new MeerKAT pulsars.** Nine sources reached the population cutoff, against 6.42 expected by chance (one-sided p = 0.198). A control using a gap of two rotations yielded four. The lowest individual p was 0.00111 for J1844−0433, rising to 0.732 after correcting for 657 sources. Both decision thresholds were 0.025.

## A sign that cancels

The [previous receiver](../deep/response/README.md) needed the distant sender and the receiver to derive the same sign from four pulse energies. If their measurements disagreed, recovery deteriorated. Here the sender transmits a reference along with each piece of the message.

A sign describes which of two quiet intervals contains more energy. Let K be an unpredictable sign. The sender transmits K on one rotation and K × bit × chip one rotation later. Their product is bit × chip because K² = 1. This works even if the receiver has no idea how the sender chose K. Noise in the transmitted reference still matters.

Every four rotations the sign can change. One bit spans eight such pairs. The eight known chip signs follow the Thue–Morse pattern **+ − − + − + + −**. They let a receiver check for a common timing pattern even as the message changes. We chose this sequence from [three synthetic comparisons](search/design.json) and fixed the [search protocol](protocol.md) before opening the new profiles. The principle of sending a reference is established in [communications research](https://doi.org/10.1109/JSAC.2005.863828). The test here concerns a specific pattern of paired off-pulse contrasts. Even a detection could not prove that the transmitter used a pulsar key.

## What we measured

The [selection and checksums](data/README.md) cover 665 pulsars from the [MeerKAT archive](https://doi.org/10.5281/zenodo.18980772). None belong to the two earlier samples or the pilots. Four had no valid baseline and four lacked the required pair of quiet intervals. The remaining 723,067 rotations span 137.30 hours. After trimming partial segments, 705,664 rotations entered this search, covering 134.85 hours of rotation time. Only two short windows per rotation enter the timing statistic.

For each pulsar the receiver tried all 32 offsets. It removed a repeated pattern across words in each segment and measured whether the remaining doublets still supported the same boundary. Each of 65,535 null draws shifted the candidate boundaries independently between segments and repeated the full search over offsets. The population count uses the first 4,095 draws. Coherent interference, pulsar variability and long-range correlations can violate the assumptions. The [noise calibration](controls/README.md) gave 119 of 12,288 at the population cutoff, compared with 120 expected. This exercise cannot calibrate the far tail of the individual search.

[Source scores](search/scores.csv) · [Population results](search/summary.json) · [Paired injection results](search/README.md)

## Reading a message and finding one are different tests

![Recovery and bit accuracy when the receiver has an imperfect local key](search/recovery.png)

At one local noise scale, with timing supplied, a receiver using the sent reference read **3,876 of 4,074 planted bits**. When the local key disagreed half the time, the local-key receiver read 2,000 of 4,074. In the full search with unknown timing only **21 of 256** planted messages cleared the threshold for an individual source. No unrelated control passed. This limits what the null observation can rule out.

## Reproduce

From the repository root with the [project environment](../../requirements.txt), run `python pulsekeys/reference/verify.py`. Add `--full` to repeat every source rank and injection. For a fresh run of the separate synthetic calibration use `python pulsekeys/reference/controls/calibrate.py`. The [data instructions](data/README.md) cover raw replay. The 5.88 GB of byte ranges are held in a local cache. The repository includes digests, derived windows and all code needed for offline scoring.
