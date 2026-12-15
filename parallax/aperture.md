# Image checks

Use a circular 2.5-pixel aperture with subpixel sampling, sky from the 5–9 pixel annulus and unflagged neighbours within 3.5 hours. Require the central exposure to encompass the selected CCD midpoints with two seconds to spare at both ends. Use separate medians before and after the flash. Noise is the greater of scaled MAD about those medians and the central flux uncertainty, including the sky estimate. Inflate for four to six baseline frames per side.

Use the larger central excess against either side when looking for missing light. Use the smaller when counting visible brightenings. Both require five noise scales. Add a Gaussian point source (σ = 0.9 pixels, full predicted flux before aperture losses) to the central image. Measure recovery as a five-scale change against both sides. Check brighter injections at 5 and 20 times the forecast. This omits extra photon noise and frame-level rejection.
