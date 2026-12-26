# Does an opaque edge have the assumed response?

The simple test treats the stellar disk as uniformly bright. After measuring both channels we add a numerical sensitivity check. This leaves the original three thresholds fixed.

Let s be the unobscured fraction of the stellar **radius**, μ the direction cosine and I = 1 − u + u μ the local intensity. A circular opening accepts μ from √(1 − s²) to 1. We consider the following effects.

* The disk-integrated radial velocity of radial motion is proportional to the intensity-weighted mean μ with integration measure μ dμ. Blocking the limb increases this mean. Assuming u = 0.6 in the optical, integrate this change over true displacement, normalize the two endpoints and invert numerically to infer true excursion x at the measured spectroscopy phases.
* In the infrared take u = 0.2. At unchanged temperature the K radius proxy is multiplied by the square root of the transmitted fraction of the μ I integral. This assumes a gray opening.
* Integrate the circular visibility on each actual baseline B, with kernel J₀(π B θ √(1 − μ²)/λ), where θ is the full angular diameter in radians. Infer the diameter that gives the same visibility with an intact limb profile on the first lobe. Use λ = 2.16 μm. This narrow-band calculation provides a sensitivity estimate. Original bandwidth, calibration and circumstellar emission require fuller modeling.

Use the ordinary FLUOR fit for the radius scale. Normalize each calculated response to the undistorted excursion, retaining each channel's own measured gradient and nuisance offsets in insertions. The ordinary and simple cap simulations use the identical sign realizations. We first verify numerical agreement with a hard cap for a uniform disk and fixed projection factor.
