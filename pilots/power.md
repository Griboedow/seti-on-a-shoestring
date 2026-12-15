# Sensitivity

For each star draw 64 signed bins, stratified across all 1,024 possibilities. Add 4, 8, 16, 32 or 64 photon pairs per half at the bin centre. The two energies are 0.8 and 1.6 keV. These are ideal detected photons before pair selection. We assume no additional jitter.

Sample visits by scheduled exposure. Discard arrivals in missing exposure or across a good-interval boundary. Draw each detector independently from the recorded events in that visit. Rerun pair selection, nomination, late confirmation and both vetoes. A success must recover the exact bin.

[Local recalculation](inject.py) reads three unchanged events on either side of every insertion. The [full merge check](test_inject.py) agreed in 160 synthetic trials and 100 insertions of pulse trains into four early observations.

Run `python -m unittest test_pairs test_inject`, then `python test_inject.py --archive` and `python inject.py` after validation.
