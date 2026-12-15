# Do both stars glow more brightly in the infrared after a flyby?

**No excess of jointly red pairs appeared after closest approach.** Both stars were in the red tail in 11 of 7,434 past encounters (0.148%) and 13 of 7,842 future encounters (0.166%). The [registered](https://github.com/Griboedow/seti-on-a-shoestring/blob/f028e8d/encounters/protocol.md) one-sided test expected 11.58 past cases under the null and gave **p = 0.671**.

![Observed count and power for three W3 brightness changes](encounters.png)

[Gaia DR4](https://arxiv.org/abs/2612.06191) supplied 146,224 optically selected stars. After removing suspect measurements, young association candidates and dense groups, 131,043 remained. Of 78,596 possible passages, 53,529 survived uncertainty tests. Hash ordering retained 25,823 disjoint pairs, of which [15,276](pairs.csv) had two usable AllWISE colours. Each star was compared with 256 optical and kinematic neighbours drawn from 60,605 separate field stars.

The [median passage](balance.csv) was at 0.99 pc and 66 km/s. The design favours sustained emission after high-speed encounters. [Doubling the velocity errors, excluding slow stars and using sky neighbours at other distances](checks.csv) gave no positive result. Re-pairing within time arms to preserve the measured single-star rates gave p = 0.396 for the contrast.

[The strongest past pair](doubles.csv), Gaia DR4 6902748228406142848 and 6903480296991437440, passed 1.11 pc apart about 47,000 years ago. Their W2−W3 residuals were +0.336 and +0.160 mag. The weaker star cleared its threshold by only 0.020 mag, with a W3 uncertainty of 0.085 mag and only a W4 upper limit. [Image checks](blends.csv) found no Gaia neighbour within 7″ of either. One future control showed a 4.4″ W2–W3 offset, consistent with confusion. No double-tail pair had residuals above 0.20 mag in both stars.

In [1,000 simulations per amplitude](power.csv), brightening W3 alone by 0.20 mag in both stars of 25 random past pairs gave 91% detection power. This conditional sensitivity cannot exclude rarer, brief, one-sided or cooler signals. [Methods, data sources and reproduction](methods.md) include a download-free audit.
