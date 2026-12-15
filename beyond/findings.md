# A signal meant for the star behind us

Of [1,619 × 30,711 possible paths](counts.json), 190 passed within 5′ as seen from the sender. Letting the receiver move added eight otherwise missed pairs. Even the closest axis passed about 765 au from us. Only fairly wide beams could reach us.

[One catalogue line](veto.md) matched the drift. It failed the comparison cut and lay on a [broad rise in power](offsets.md).

For [24 other pairs](archive.csv) we tested 560,720 frequency steps in the first two target visits. The [best minimum score](predictions.csv) was 2.51, below 3. **None of 24 fixed frequencies passed the [third visit](validation.csv)**. At one, two and four local noise scales per integration, we recovered [5, 587 and 767 of 768](power.csv) simulated lines within 3 Hz. Weak or intermittent signals could escape.

[Protocol](protocol.md) · [Methods](methods.md) · Run `align.py`, `coverage.py`, `hits.py`, then `retrieve.py` and `score.py` first without and then with `--late`, followed by `power.py`.
