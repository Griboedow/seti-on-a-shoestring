# Reading the measurements

## Three successive clocks

A recognized pulse shape sets the start of each gated Fourier transform. The complex coefficient at a given signed baseband frequency supplies one angle per scheduled spin. A third clock describes how fast a hypothetical sector boundary rotates **at those sample times**. A field need not keep its phase from one spin to another merely because a pulse profile does.

We use 192 spins to fit the grid, then two consecutive groups of 96 for forecast checks. The three groups supply at most 191, 95 and 95 one-step pairs, and 190, 94 and 94 triples. Only the first group affects selection. Taking the largest padded FFT coefficient is a competitive search. The 8,192 frequencies sampled from 191 products are strongly correlated, as are harmonics and the two projections. We assign no trial-based significance. In each feed, 14,418 of 16,384 FFT bins enter the power screen. At each included position we preserve one strongest slope per order and test that slope alone against all the other checks.

The [power table](pulse.csv) uses the per-spin difference divided by the sum of on and comparison powers. The t columns are the corresponding mean divided by a sample standard error, without a model of correlation between spins. The [attrition table](attrition.csv) is cumulative through each block. Power counts positions. Remaining columns count position/order pairs, starting with the two projection thresholds regardless of power, then imposing power, control magnitudes and both angular spread checks. A surviving order must also have been the lowest admitted order at its position on A to enter chosen_orders. The [sky table](sky.csv) keeps a maximum even if no position qualifies. A diagnostic row cannot become a promoted forecast.

## Why measure changes in the labels?

The receiver knows φ and ω only modulo 2π. Adding whole turns to either can shift all decoded sector numbers by a + bn modulo m. For a fitted orientation and slope the label convention used here is

`floor((mθₙ − φ − ωn)/(2π)) mod m`.

Subtracting two consecutive first differences eliminates a + bn. We compare these modular **second differences** to the known injected truth within B and C. With all spins available, 94 per group × 2 groups × 64 positions gives 12,032 comparisons per setting. They share symbols. Even a perfectly recovered sequence of these differences would leave the first two labels undetermined. A change of angular coordinate or global reversal of spectral convention changes the meaning assigned to individual sectors.

[Replay columns](sensitivity.csv) use the following conventions.

* acquired counts the modified position winning A against every eligible unchanged rival. passed requires the selected order to survive all groups. harmonic counts a surviving higher multiple of the requested order. multiple counts modified positions admitting more than one order on A.
* grid counts all-group passes at the supplied position and order before competition. Subtract lost_lower and lost_other to obtain exact order and position recovery under blind selection. With an empty original A list, a synthetic bin still has to meet every discovery cut.
* labels and correct assume the true bin and order, including missed acquisitions. exact_labels and exact_correct also require blind recovery. Carrier, fixed-sector and periodic controls transmit no external data, so they have zero scored labels. median_rate_error is the circular absolute error of the powered rate in turns per spin at the requested order, even when that order fails. For controls without an identifiable rate this field is descriptive only.
* The moving receiver searches an FFT slope for each order. The stationary comparison fixes the slope at zero while keeping the same gates, thresholds and data. A centered PSK **waveform** tests whether a conventional alphabet can mimic the sector rule. This comparison does not implement a conventional PSK decoder.

The raw-angle veto tests every equivalent slope. An affine sequence of sector labels can be absorbed as a change of slope and origin. This makes some message-free counters easy to reject. A periodic table with non-affine labels can evade that test. Shared doubled phases, label recoverability and deliberate communication are separate claims.
