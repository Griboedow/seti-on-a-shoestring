# Can the search find a rule it was never given?

Before running the recovery trials take the 24 planet hosts with the smallest SHA-256 of their decimal TIC IDs among the old panel having at least one A and B observation with crowding at least 0.8. Use the same earliest selected visits as the main study. Keep all losses. Input amplitudes refer to the half span between extreme nominal levels, as a fraction of each visit's median corrected flux. Apply CROWDSAP dilution to raw aperture additions. Leave the observed sky unchanged.

Use one hidden noninteger duration uniform between 3.8 and 8.6 exposures and independent phases. B has a 0.3% longer duration. Treat each exposure as a rectangle at its measured barycentric time. The receiver receives only the modified samples. Use the same timing and brightness backgrounds across amplitudes. Refit all model choices in each trial.

- **Ternary memory.** Start with two independent uniform digits. The next is the sum of the preceding two plus a fair random zero or one, modulo three. Every adjacent pair is uniform in law. From each pair one of three successors is forbidden. Test 0.1%, 0.3% and 1% half spans.
- **Ternary frames.** Draw fresh independent first and second digits. Set the third to their sum plus one, modulo three. Test the same three amplitudes.
- **Four levels.** Use independent first and second digits, then the first plus a fixed permutation (2, 0, 3, 1) of the second, modulo four. Test at 1%. Word length remains three.
- **Controls at 1%.** Independently drawn ternary levels. A stationary ternary chain which holds its current level with probability 0.8 and otherwise redraws uniformly. A smooth periodic sum of three harmonics. A switch of the ternary frame from plus one in A to plus two in B. Include unchanged data for both sectors.

For the three target waveforms and the discrete controls, superpose a small within-level component of amplitude 0.035 using inverse branches of a full skew tent map with peak at 0.41. Integrate exactly at the exposure times. Report the two tracks separately. A crossing needs a margin of 0.025 in A and B and the usual duration test. A correct setting additionally requires the data-driven clock in both records within 0.5%, the planted alphabet, history length two and the intended track. Report performance after the same late-data controls as the search. No unique causal attribution is possible. An autonomous random generator can obey precisely the ternary memory rule.

Seeds for duration and waveform are [730114, TICID] and [430911, TICID, stage] respectively. Test the old panel before interpreting the new one. The new panel never supplies training examples for the injections.
