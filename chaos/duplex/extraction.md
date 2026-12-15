# Figure 5 extraction protocol

This is a measurement audit only. [Wagemakers, Buldú and Sanjuán (2008)](https://doi.org/10.1209/0295-5075/81/40005)
already present the two recovered signals and the absolute difference in a
bidirectional Mackey–Glass circuit experiment. Use page 4, Figure 5 in the
[URJC manuscript](https://hdl.handle.net/10115/81697). The earlier
[QCL digitization](../qcl_light/protocol.md) concerns separate laser data.
The repository search found no previous extraction of these circuit traces.

The paper, path lengths, a few initial vertices, colors and tick positions
were inspected during source selection. A short displayed pulse appears
narrower than the nominal 12.5 ms interval. This plan precedes the full
reduction and duplicate-edge comparison. Do not score either receiver or
the difference against commands, infer messages or assign bit cells here.

1. Require the exact archived PDF, SHA-256
   `8aaa542afeb52f2797fe19c063a7f9403c23ce924d8134fc453e26b3765bd558`.
   Check panel labels, ticks and color against a local Poppler render.
   Keep the source, render and all trace arrays in ignored scratch space.
2. Select all seven long stroked polylines in Figure 5 from their geometry,
   color and panel. Keep native vertices, ordering, polarity and individual
   time coordinates. Treat horizontal simplification as a drawing feature.
   Do not interpret vertices as raw samples. Use a single linear time axis
   fitted to the seven labeled major ticks from 2.5 through 3.1 seconds.
   Convert ordinates independently from each panel's labeled tick marks.
   Keep the bottom scale in displayed units if no physical unit is given.
   Record tick residuals, support and monotonicity. Do not apply a delay.
3. Keep the two black commands and the two colored copies separate. Check
   that each has two ordinate levels. Normalize its own low and high to zero
   and one. Pair top with the higher bottom copy and middle with the lower
   bottom copy, using their plotted order alone. Derive each transition at
   the midpoint of the two vertices bracketing the crossing. Check direction,
   count and initial/final levels independently. If consistent, pair edges
   in order and report signed and absolute timing differences, without
   optimizing alignment. Report the total duration of unequal labels on
   common support using the union of edge times. Include the longest
   horizontal vertex gap and shortest spacing of consecutive transitions.
   Record any disagreement instead of replacing either trace.
4. Validate axis geometry, trace identities and duplicate diagnostics offline.
   Pin code, protocol and summary checksums. A separate analysis can use the
   local loader. This extraction makes no physical or astronomical prediction.
