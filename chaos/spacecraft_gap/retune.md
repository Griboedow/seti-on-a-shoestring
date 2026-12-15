# When does a frequency update earn its cost?

This is a follow-up after the [two primary intervals](late_lock.json). The first pilot selected 12 Hz in each receiver. All paid update seconds in the late interval selected 10 Hz. At 10 ms a paid update cost more successful trials per second than it gained. At 250 ms, the late interval's received power was about 41% of the earlier power at the unchanged reference. We have seen no samples from 23:40:00 through 23:44:16 UTC on day 122.

A four-position contrast removes a constant slope of the **observed** angles. It cannot restore signal amplitude lost inside one accumulation. With L samples and frequency mismatch f, the squared response of a rectangular mean is

`[sin(πLf/1000)/(L sin(πf/1000))]²`.

For f = 2 Hz it is about 0.999 at 10 ms but only 0.405 at 250 ms. Using the FFT peak rounded to a hertz can give an imprecise mismatch estimate. A peak in a previous interval cannot establish the true receiver frequency in the next one.

## New predictions before retrieving the comparison

Use the untouched 256 seconds starting 23:40:00 UTC from both Goldstone receivers. Keep the 12 Hz reference from the original calibration. Compare three schedules in 10 and 250 ms slots. The first uses that reference without change. The second pays one full second once at the start of the new interval and holds those integer-Hz peaks. The third spends the first second of every 16 seconds as in the original comparison. The first schedule is also scored on the same packet subset as each update option. No packet straddles a calibration second. Use the same signed quadrature correction and the same three readings 0,1,3. Fit no phase and classify no original states.

* Predict at least a 1.5× increase in mean power on **both** arms for the periodic update at 250 ms versus the matched fixed subset. At 10 ms predict a power ratio in [0.98, 1.02] on both. Retain all intervals regardless of outcome.
* With the negative doubler and π/64 command predict periodic updates earn more jointly correct decisions per scheduled second than the original fixed setting at 250 ms, fewer at 10 ms. Also predict a single paid update beats periodic updating at 250 ms. Charge all lost seconds. Tabulate the stronger π/32 and smaller π/128 commands without a separate threshold. Include the passive and four-reading comparators. These are engineering outcomes on two receivers in one pass. Neither the disturbance nor the applied signs are independent draws across all rows.
