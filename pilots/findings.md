# No star-specific delay

From **126,123,372** NICER events in 36 stellar fields, 10,981,346 pairs met the detector, energy and timing cuts. We [froze 22 forecasts](https://github.com/Griboedow/seti-on-a-shoestring/blob/28ca4fd/pilots/forecasts.csv) before retrieving 546 later visits. [Three repeated](validation.csv). All three also stood out in seven pooled background fields and other stars.

![Later observations of UX Arietis and recovery of simulated signals](timing.png)

At UX Arietis, 25,831 pairs fell in the predicted 48–56 μs bin. [Reversing the colours](order.csv) gave 25,948. The smallest one-sided order p was 0.145 across all forecasts. A [random stream](poisson.csv) reproduced the [bias towards short intervals](diagnostic.md). The flat baseline fails at high rates. Zero tails denote numerical underflow.

[Recovery](power.csv) was 29%, 46% and 57% at 8, 16 and 64 ideal pairs per half. Background and other-star vetoes rejected 33% of trials. This [timing test](protocol.md) cannot identify quantum communication.

Use the published schedule or run `catalogue.py` and `select_visits.py`. Run `retrieve.py` for early and `--blank`, `pairs.py`, both scripts with `--late`, then `order.py`, [`inject.py`](power.md) and `figure.py`.
