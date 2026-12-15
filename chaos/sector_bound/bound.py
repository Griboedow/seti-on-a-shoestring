"""Causal minimax forecasts of the scaled axis and two future product phases."""
from dataclasses import dataclass
from math import inf, isfinite, tau


@dataclass(frozen=True)
class Forecast:
    """The angle estimate is (gain + trend) D[-1] - trend D[-2]."""

    gain: int
    trend: int
    width: float  # Uncapped half-width in the same angular units as the bounds.
    future: int  # Variance factor for future raw measurement noise.

    def predict(self, older, newer):
        """Any representatives of the two angles are valid, modulo one turn."""
        return self.gain*newer + self.trend*(newer - older)

    def radius(self, cycle=tau):
        return min(self.width, cycle/2)

    def variance_factor(self):
        """Residual variance divided by iid scaled angle variance.

        The target for X is the true axis. D and E use future noisy measurements.
        """
        p, q = self.gain + self.trend, self.trend
        return 5*p*p + 4*p*q + 5*q*q + self.future


def bounds(h, speed=inf, curvature=inf):
    """X, D and E at h >= 1 ticks after the last raw observation."""
    if not isinstance(h, int) or h < 1:
        raise ValueError("h must be a positive integer")
    if not (speed >= 0 and curvature >= 0 and isfinite(min(speed, curvature))):
        raise ValueError("Use nonnegative bounds with at least one finite")
    # Include the slope correction only where it reduces the worst-case error.
    # A tie goes to the shorter filter, with less read noise.
    u = [min(speed, (i+2)*curvature) for i in range(h+1)]
    move = [int((i+2)*curvature < speed) for i in range(h+1)]
    prior = 2*u[0] + sum(u[1:h])
    k = 2*move[0] + sum(move[1:h])
    jump = min(curvature, 2*speed)
    span = min(2*curvature, 2*speed)
    return {
        "X": Forecast(1, k+move[h], prior+u[h], 0),
        "D": Forecast(1, k, prior+jump, 5),
        "E": Forecast(3, 3*k+move[h], 3*prior+u[h]+jump+span, 17),
    }


if __name__ == "__main__":
    from math import exp, radians

    print("C-only coefficients before circular saturation")
    print(" h      X      D      E")
    for h in (1, 2, 4, 8, 16):
        model = bounds(h, curvature=1)
        print(f"{h:2}", *(f"{a.width:6}" for a in model.values()))
    v = (4*radians(1))**2
    for target, a in bounds(1, curvature=0).items():
        factor = a.variance_factor()
        print(f"{target}   variance {factor}v   zero-bias mean cosine {exp(-factor*v/2):.6f}")
