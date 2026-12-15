# Missing DR24 associations

The strongest TESS pair failed the discovery gate. Its first star is visible in the predicted ZTF exposure but its nearest DR24 reference is about 2.47″ away, beyond the [default matching radius](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_pipelines_deliverables.pdf#page=51). The star moves about 0.58″ per year. The direct exposure cannot replace a missing light-curve record in the primary test.

For uncovered targets only, use the [individual PSF catalogs](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_metadata.html). Keep the original exposure. Before looking at any comparison dates, take the nearest 12 earlier and 12 later distinct nights in the same field, quadrant and filter, with the original 30 s exposure and image quality cuts. Exclude ±1 day and stop at 365 days. Use one exposure per night, nearest in time. No replacements after checking the star.

Match the TESS position shifted by TIC proper motion at each comparison date. Keep the 1.5″ match and 3″ ambiguity limits and use only unflagged detections. Measure local controls at the original frame's coordinates. Use catalog magnitude plus MAGZP and the catalog's own sigmag. Apply the same 20-visit baseline, three to eight controls, excess and uncertainty calculation as for the main test. These numbers diagnose coverage and are reported separately.
