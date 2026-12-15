# From peaks to a prediction

Freeze [512 levels](levels.csv) and [1,091 files](plan.csv), using evenly spaced available sectors. TIC 192543856 and 192543860 share two [early peaks](peaks.csv) and cannot count as independent sources.

- Use four consecutive good two-minute points. Preselect all four ≥0.35 times the predicted excess above a 51-point median in corrected flux. Compare separately to the median 14–34 minutes before and after the block. Require ≥7 good points per side. Divide the SAP excess by CROWDSAP and require crowding ≥0.7.
- In both reductions require the shoulder medians to agree within 30% of the predicted rise. Require a rise within 10% of prediction in the four-point median and within 15% in every sample. Measure against the mean shoulder level.
- Require two qualifying blocks a day apart. Veto any otherwise quiet block above 1.25 times prediction in all four samples in both reductions. Check levels divided and multiplied by 1.5 and compare with the 500 lower-ranked stars.
- Add two plateaux lasting four and eight full cadences, with half-height edges. Measure recovery including the veto. Check image location for any primary survivor. A catalogue ID can share another star's light.
