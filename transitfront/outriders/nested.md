# Recompute the screening thresholds in synthetic data

The original analysis and fixed-threshold simulations are complete. A single compact shadow on one side can pass the original cuts because even a tiny positive partial estimate satisfies the rule on the other side. Also, strong signals contribute to the residuals from which we estimate thresholds. These issues matter for the response of the search. No new detection claim is possible with these data.

Repeat all 21 cases with fresh signs for the input noise (seeds 48812–48813) and the original 4,096 draws per case. Refit each night's ordinary trend on each synthetic observation, then recalculate the ranks at that observation's selected spacing using the maximum across the three spacings in **each** cyclic shift or wild draw. Use the same 3,420 combinations and 65,535 signs as the original test. We may skip later calculations after a failed gate. Check the vectorized ranks against the original implementation.

Keep the original screen and tabulate separately an added requirement that the smaller of the two TESS partial slopes reach half the larger one in each season. This is a retrospective sensitivity comparison. The input errors still come from the original fitted exterior residuals. Simulations retain the published normalization and cannot restore signal lost in flattening.
