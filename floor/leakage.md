# How much can the nearby source contribute?

[WISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4c.html) fits blended sources jointly. The [earlier check](neighbour.csv) modelled average overlap. We found no bound on its contribution to the [phase contrast](matched.md).

Allow zero to all of the [neighbour's catalogue flux](../magnetic/neighbours.csv) to enter **each scan independently**. Before subtraction, the two phase means can differ by at most that flux through leakage alone. The later medians have the same bound divided by the smallest field scale. Add both limits. Compare with the observed contrasts, their error ranges and the faint-side changes.

This assumes constant neighbour brightness and positive additive leakage. A poor profile fit can also misassign the binary's own light.

## Result

At W2 = 12.31 the neighbour supplies 2.046 mJy. Its [maximum effect](leakage.csv) on the contrast is **4.10 and 4.12 mJy**, versus 11.03 and 11.83 observed. Even the lower ends of the [error ranges](matched_errors.csv) exceed these caps by 3.72 and 4.45 mJy. For the faint side alone both expanded ranges include zero. These are conditional bounds.

[Plan](https://github.com/Griboedow/seti-on-a-shoestring/blob/965d1a4/floor/leakage.md) · Run `leakage.py` offline.
