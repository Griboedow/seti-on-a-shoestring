# Timing and photometry

Intersect 121,895 flares with 713,382 pointing records. Of 9,921 approximate matches, check the top 720 against [image corners](polygons.csv). Inspect the first 256 on silicon. Of 93 with good [TESS brackets](space.md), 59 give positive forecasts.

Use [JPL vectors](../footprints/vectors.csv) to solve for spacecraft reception time and project the displacement from Palomar onto the plane perpendicular to the star. The TESS file clock corrections agree within 0.016 s. Matched ground epochs agree within 0.42 s of the calculated heliocentric times.

For a replay use the published tables, lock and code in this directory. Rebuilding the pointing metadata with `pointings.py` and `targets.py` is optional and can change raw file order. Do that in a separate checkout. The [uniform ground route](distribution.md) uses the DR24 archive. The [native comparison](native.csv) on the first two predictions and four comparison measurements agrees within 0.000001 mag. `palomar.py` is an optional direct IRSA route and can be slow.

~~~sh
python test_space.py
python rebuild.py
python separation.py
python distribution.py
python native.py
python quiet.py
python nights.py
python unmatched.py
python pixels.py
python resolved.py
python figure.py
~~~

[Selection](selection.md) · [Quiet nights](quiet.md) · [Bright incomplete cases](nights.md) · [Unmatched stars](unmatched.md)
