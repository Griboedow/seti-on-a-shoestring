# Is KIC 8633785 red enough to hide a gray eclipse?

**The pre-fade colors look ordinary.** To explain the shallow infrared eclipse with steady extra light, the eclipsed star would have to be unusually blue in G−W1 and G−W2 for its apparent optical color. The first 100-star comparison missed our threshold. A narrower comparison on 132 new stars found a mismatch in both infrared bands, even among stars with the same halo warnings.

This challenges one explanation of the [reported fade](https://doi.org/10.5281/zenodo.25618859). Color-dependent extinction, a blend changing the optical color or intrinsic variability remain plausible. The measurements give no evidence of engineering.

## What dilution predicts

The [earlier analysis](../../transitfront/veil/giants.md) allowed any opaque shape on a steady photosphere. To hide enough infrared fading, a constant source would need to supply at least 56% of baseline W1 and 57% of W2. That much extra light should also show up **before** the event.

For a magnitude drop m, write L(m) = 1 − 10^(−0.4m). At each visit let b be the minimum allowed infrared drop of the bare star, given the observed G drop, and y the actual infrared drop. If the star supplies all G, it can supply at most L(y)/L(b) of the infrared light. Thus G−W for the combined system must exceed the star's color by at least 2.5 log10[L(b)/L(y)]. Even steady contamination in G preserves this [bound](plan.md), although it can change which stars make good optical comparisons.

Taking the strongest [visit in each band](limits.csv) requires **0.895 and 0.908 mag** of extra color. Allowing G to fade 0.02 mag less and both infrared measurements to fade 0.02 mag more reduces those requirements to **0.520 and 0.502 mag**. These shifts are allowances, with no assigned probability.

## What the catalogs show

[Gaia DR3](https://gea.esac.esa.int/archive/) source 2079858258356163200 has G = 14.643 and BP−RP = 1.365. The [AllWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html) counterpart J194033.77+444321.4 lies 0.020″ from its propagated position. W1 = 12.097 and W2 = 12.145. Its `hh00` flags warn of possible scattered light in both bands.

![Optical peers and upper limits on the color of the eclipsed star alone](colors.png)

Each dot is one peer. Dashed lines show KIC 8633785. Shading marks the allowable colors of the eclipsed star with the 0.02 mag allowances. Bars extend from the peer median down by the larger of 0.10 mag and three robust scatter estimates. Our mismatch rule requires the bars to stay above the shaded region **in both bands**.

| Reference group | G−W1 excess | G−W2 excess | Both thresholds cleared? |
|---|---:|---:|---|
| [First 100](budget.csv) | 0.045 | 0.088 | No |
| Nearest 50 of those 100 | 0.019 | 0.076 | Yes |
| [Outer 100, clear flags](outer_budget.csv) | 0.014 | 0.042 | Yes |
| Outer 32, halo flags | 0.010 | 0.056 | Yes |

The [first plan](plan.md) matched G, parallax and BP−RP within a 0.4° field. None of the [100 peers](peers.csv) was as blue as required, but the broad BP−RP allowance of 0.20 mag left considerable scatter. The W1 and W2 gaps of 0.474 and 0.414 mag fell below cuts of 0.566 and 0.525.

After seeing this split, we [fixed a second comparison](annulus.md) with BP−RP within 0.05 mag and an outer field from 0.41° to 0.80°. Of 131 eligible clear-flag matches we kept the nearest 100 in optical properties, plus all 32 halo matches. The [new references](outer.csv) share no Gaia or AllWISE IDs with the first group. The two outer medians differ by only 0.004 and 0.014 mag. Replacing the target's AllWISE measurements with the [pre-event NEOWISE baselines](../../transitfront/veil/visits.csv) preserves all four decisions.

## Sensitivity and limits

Treating each peer in turn as the observed system gave a mismatch for [39/100 first comparisons](controls.csv) and [99/100 clear and 32/32 halo comparisons](outer_controls.csv). After adding the required 0.520 and 0.502 mag excesses, just one halo peer and no others still gave a mismatch. Adding the nominal excesses left none. These insertions keep selection fixed and do not simulate source extraction.

The outer check reuses the event and follows an exploratory choice. The optical peers need not all be giants. Halo flags do not specify local illumination. The measurements span years, the optical and infrared eclipse visits are asynchronous and the limb models use proxy filters. Resolved photometry or spectra separating the two components would directly test the critical assumption that the eclipsed star resembles the combined optical source.

## Replay

From this directory in the [project environment](../../requirements.txt), run `python verify.py` offline to check the saved tables. To reproduce the catalog match, run the commands below. The [inner](sources.csv) and [outer](outer_sources.csv) manifests record downloaded byte hashes. Row order can change on a new query. Compare the selected IDs and photometry.

```sh
python catalog.py
python measure.py
python annulus.py --fetch
python plot.py
python verify.py
```

Omit the first command and the `--fetch` option for an offline replay from the saved stellar samples. Data from ESA Gaia and DPAC, NASA and IPAC AllWISE and NEOWISE.

[Five follow-ups](../README.md) · [Candidate review](../../review/README.md)
