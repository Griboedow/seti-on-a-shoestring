# Hardware return maps and a small upstream phase perturbation

[The first two-oscillator experiment](https://doi.org/10.1134/S1063776106020166)
and [a later delayed-feedback experiment](https://doi.org/10.1134/S1063785008090162)
already identify positive phase doubling. [Kuznetsov, Kuznetsov and Sataev](https://doi.org/10.1134/S1063784210120017)
derive an approximate negative doubling in a different, numerically studied
parametric design. The [four-read model](../kick_reference/negative.md)
uses this negative sign to tolerate one missing read. The [sky replay](../missing_phase/README.md)
uses a hypothetical actuator. We found no previous quantitative comparison
of these hardware figures with the phase tolerances in that benchmark.

**New question.** Do the displayed transitions support the narrow residual
needed for a state-independent constant-offset reading of an upstream
kick of ±π/32? We expect positive doubling to describe the direction and
magnitude of the winding, while a single constant offset may not capture
the angular deviations on that scale. This is a geometric audit of
selected drawings. The papers, rendered axes, image orientation, image
dimensions and visible nonuniform slopes were inspected before this
protocol. No numerical phase fit or width was computed.

1. Extract the separate single-bit bitmap objects from the [2006 paper](https://sgtnd.narod.ru/papers0/2006JETPE.pdf),
   PDF page 8, Figure 9b and d (N=8 and 4), and the [2008 paper](https://journals.ioffe.ru/pjtf/2008/18/p1-8.pdf),
   PDF page 5, Figure 2b (N=6, lower experiment and upper simulation).
   Check hashes before processing. Do not redistribute images or pixel
   coordinates. Native pixel centers follow the PDF image transformation.
   Keep black ink within the plot frame. Exclude all vector annotations.
2. In 2006 use both axes from −π/2 to 3π/2 as drawn. In 2008 use linear
   fits to the 0, 2, 4 and 6 radian ticks on both axes. Repeat with the
   2008 plot frame interpreted as exactly 0 to 2π. Both axes increase right
   and up on the rendered page, despite the opposite vertical image
   transforms in the two files. No reflected axis chosen by score.
3. For each integer g from −4 to 4, form exp(i(y−gx)), where x and y are
   input and next phase. Average within 64 equal input-phase cells,
   then average the complex cell means equally over occupied cells.
   Its magnitude measures alignment after a free constant offset.
   Require at least 75% of cells occupied, g=+2 to win with a magnitude
   ≥0.70 and a margin ≥0.20 over every alternative in each experiment.
   Repeat with 32 and 128 cells. The point density carries no sample
   weights. Report the simulation separately.
4. For g=+2 and −2 find the best uniform radius after a free constant
   offset. On the circle this is half the complement of the largest gap
   between residual angles. Compute for all foreground centers, for the
   angles of the within-cell complex means, and for the shortest arc
   covering at least 95% of the latter. The last two test stroke thickness
   and isolated marks. Record the minimax offset for the full ink.
   Express the angular allowance for a two-native-pixel displacement on
   each axis as 2 times (|g| times x scale plus y scale). This bounds the
   possible change of the optimal full-ink radius under those coordinate
   perturbations, with membership held fixed. It is not a bound on the
   original apparatus or the plotting software.
5. A perfect one-step reference with known state and offset and |g|=2 has
   signed signal of magnitude 2δ = 11.25°. A uniform residual radius below
   that would suffice to guarantee sign in the idealized single-step test.
   For the four-read invariant, a bound a on each post-update disturbance
   gives up to 4a for the three-update contrast, with no read noise.
   Compare to a < δ = 5.625°. Call a scale resolved against only when the
   two-pixel lower bound and the central 95% cell-radius diagnostic both
   exceed it at all tested resolutions/calibrations. Report sensitivity
   if they disagree. A passing width on a drawing cannot certify a bound
   outside its support. A wide drawing cannot rule out a state-aware reader.
6. Do not infer bit errors, temporal correlations, actuator response or
   a missing-read experiment. The order of consecutive pairs is lost.
   Include synthetic checks for wrap, orientation, the effects of fixed
   offset and the two different four-read coefficients. No real kick labels.
