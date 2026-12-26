# Does one maser peak predict two higher harmonics?

**None of 32 complete observing dates showed the predicted triple.** The 43 GHz peaks had a possible doubled-frequency counterpart on 13 dates. None had a tripled counterpart. The closest miss was 0.876 km/s, more than twice the 0.4 km/s tolerance. Ordinary gas at a shared velocity gave three-line matches on 15 dates.

![Peak pairs in two higher SiO lines compared with the harmonic predictions and equal gas velocities](multiples.png)

The three rotational transitions of silicon monoxide in WX Serpentis lie close to an integer sequence. Their small departure from exact multiples corresponds to large shifts in the stellar wind. A 43 GHz peak from gas at 8 km/s would require partners near 5.50 and 1.32 km/s. The observed 129 GHz peaks on the complete dates range from 4.4 to 11.8 km/s. The experiment is limited by the actual gas velocities.

## Checks and limitations

* The [plan](plan.md) required a common base peak, repeated matches and an advantage over swapping dates at similar stellar pulsation phases. All 15 pairs tied at zero (p = 1). Reversing the velocity shifts gave one triple. Using rounded rest frequencies gave none. The [peak comparisons](epochs.csv) give one vote per date regardless of the number of components.
* Just 20 of 106 base peaks, spread over 17 dates, predicted both partners inside the published velocity extents with the allowed tolerance. Missing weak components could change this. The measured extent is only a proxy for where amplification could occur.
* Adding both partners to a random base peak each date passed the whole test 1,024/1,024 times at 0.1 km/s scatter, 492/1,024 at 0.4 km/s and 163/1,024 at 0.1 km/s when limited to the observed extents. Shared-velocity controls passed 0/1,024. These [trials](recovery.csv) add reported peaks, bypassing blending, sensitivity limits and the physics of the pump.
* In the machine-readable table, peak flux and velocity list lengths differ at epochs 29 (86 GHz), 40 (129 GHz) and 49 (43 GHz). We used all printed velocities and no individual component fluxes. The third harmonic remains absent when these dates are removed. A public spectrum of sufficient resolution would be preferable for a deeper search.

## Reproduce

Run `python search.py && python verify.py && python figure.py`. The independent check compares observed frequencies directly. `python reduce.py` rebuilds [lines.csv](lines.csv) from [table 3](https://content.cld.iop.org/journals/0067-0049/275/2/20/revision1/apjsad7d80t3_mrt.txt) and [table 7](https://content.cld.iop.org/journals/0067-0049/275/2/20/revision1/apjsad7d80t7_mrt.txt) of [Lim et al., ApJS 275, 20](https://doi.org/10.3847/1538-4365/ad7d80), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The file retains dates, phases, peak velocities and extents. A replay reproduced every table byte for byte.
