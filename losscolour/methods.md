# Paired checks

Use the [same reducers](../floor/measure.py) at 3.4 µm with a 309.54 Jy zero point, W1 flags and a maximum saturation fraction of 0.07. Estimate W1 separately in each 2010 campaign. Divide every later W1 mean by the median late/early ratio of the matched field stars. Use the original W2 result.

Leave each reference out of its own W1 calibration. Scale its two fractional changes to the target's early fluxes, then subtract the W1 change predicted by W2 from the measured W1 change. Compare the target residual with this distribution. Count an idealized recovery when adding the proposed loss to a control's two measured changes puts it nearer the original spectrum than the alternative in W1.

The artificial changes are added after detector readout. This check captures the scatter among similar stars but cannot measure the detector's response to a real step across saturation.
