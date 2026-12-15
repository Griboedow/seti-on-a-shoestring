# Reproduction

Run in this directory with the [repository environment](../requirements.txt) and [tess-point](https://github.com/tessgi/tess-point) 0.9.5.post1. Keep the published lock. Replaying a frozen analysis requires the matching archive versions.

~~~sh
python counts.py
python gaia.py
python overlap.py
python ccd.py
python short.py
python two_minutes.py --plan
python two_minutes.py
python images.py
python measure.py
python centres.py
python windows.py --plan
python windows.py
python subtract.py
python grouped.py
python figure.py
python -m unittest test_measure test_subtract
~~~

[Image access](ffi.md) · [Gaia flags](flags.md) · [Thermal colours](colours.md) · [Image subtraction](repeat_methods.md)

Use the rows marked `ok` in [validation.csv](validation.csv) for counts. Some pandas versions display the Boolean sum in the original console output as a Boolean. Both detections were already visible before artificial signals were added. The subtraction tables count new crossings only.
