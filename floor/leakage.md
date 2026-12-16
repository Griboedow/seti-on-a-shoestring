# How much can the nearby source contribute?

[WISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4c.html) fits blended sources jointly. The [earlier check](neighbour.csv) modelled average overlap. We found no bound on its contribution to the [phase contrast](matched.md).

Allow zero to all of the [neighbour's catalogue flux](../magnetic/neighbours.csv) to enter **each scan independently**. Before subtraction, the two phase means can differ by at most that flux through leakage alone. The later medians have the same bound divided by the smallest field scale. Add both limits. Compare with the observed contrasts, their error ranges and the faint-side changes.

This assumes constant neighbour brightness and positive additive leakage. A poor profile fit can also misassign the binary's own light.
