# Continuous masks and close-time checks

The retained J1812 windows include a nominal excess of 1.57 mag for observations 17.5 days apart, amid rapid variability. A one-day match can also fail to sample the same stellar state. These checks are retrospective.

* Repeat the one-day comparison on the subset separated by at most two hours. Compare against quoted errors. In addition to ±0.10 mag of baseline uncertainty in each band and a 0.05 mag allowance at the 2018 anchor, move each observed magnitude by the larger of 0.05 mag and twice its quoted error in the direction most favorable to the screen. For repeated observations in a day use the largest quoted error. Repeat at three errors. Exclude no points for quality or disagreement. These are sensitivity tests, with no calibrated false-positive interpretation.
* Improve the annulus approximation by bounding the continuous problem from the outside. For normalized intensities a, b and arbitrary opacity h from 0 to 1 with ∫ah = x, any real λ gives

      λ x + ∫ min(0,b−λa) ≤ ∫bh ≤ λ x + ∫ max(0,b−λa).

  Choose λ from the last partially covered annulus. Both profiles are polynomials in the fourth root of projected area coordinate u = μ². Integrate their signed difference by finding polynomial roots and integrating between successive roots. Compare the finite-annulus result with this outer bound for the reported depth grid and for the J1812 windows. Check convergence, explicit random masks, and sensitivity to chromatic opacity. Record no finite magnitude limit when the screen can hide the entire star.
