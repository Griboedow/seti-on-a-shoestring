"""Independent exact checks for the causal forecast bounds. No input data."""
from cmath import exp, phase
from fractions import Fraction as F
from math import floor, inf, tau

from bound import bounds


NAMES = ("X", "D", "E")


def extrema(rows):
    return tuple((min(col), max(col)) for col in zip(*rows))


def propagation(speed, curvature):
    """Integer-rate dynamic program, in unwrapped units.

    Start at X[-2] = 0. For each final rate keep both reachable endpoints of
    X[h] since the three targets increase with X[h] at fixed following rates.
    """
    rates = range(-speed, speed+1)
    after = {a: [b for b in rates if abs(b-a) <= curvature] for a in rates}
    limits = {h: [[0, 0] for _ in NAMES] for h in range(1, 7)}
    for initial in rates:
        # Propagate relative to X[0] = 0, with rate s[0] = initial.
        states = {initial: (0, 0)}
        for h, envelope in limits.items():
            updated = {}
            for b in rates:
                endpoints = [v+b for a in states if b in after[a] for v in states[a]]
                if endpoints:
                    updated[b] = min(endpoints), max(endpoints)
            states = updated
            targets = extrema(
                (x, 2*x-y, 4*x-z)
                for a, pair in states.items() for x in pair
                for b in after[a] for y in [x+b]
                for c in after[b] for z in [y+c])
            model = bounds(h, speed, curvature)
            for before in after[initial]:
                xm2, xm1, x0 = 0, before, before+initial
                older, newer = 2*xm2-xm1, 2*xm1-x0
                for key, (lo, hi), end, shift in zip(NAMES, targets, envelope, (x0, x0, 3*x0)):
                    pred = model[key].predict(older, newer)
                    end[0] = min(end[0], lo+shift-pred)
                    end[1] = max(end[1], hi+shift-pred)
    for h, limits_at_h in limits.items():
        for name, pair in zip(NAMES, limits_at_h):
            w = bounds(h, speed, curvature)[name].width
            assert pair == [-w, w], (speed, curvature, h, name, pair, w)


def orbit(speed, curvature, h, scale, m=5):
    """Construct two histories of actual angles, using rational turns."""
    n = 24
    u0 = min(speed, 2*curvature)
    x = {j: F(2*u0, 2**(-j)) for j in range(-n, 1)}
    rate = u0
    for j in range(1, h+3):
        if j <= h:
            rate = min(speed, rate+curvature)
        else:
            rate = max(-speed, rate-curvature)
        x[j] = x[j-1]+rate
    x = {j: scale*a for j, a in x.items()}
    for j in range(1-n, h+3):
        assert abs(x[j]-x[j-1]) <= speed
        if j > 1-n:
            assert abs(x[j]-2*x[j-1]+x[j-2]) <= curvature
    theta = {}
    u = F(5, 37)
    v = (u-x[-n]) % 1
    for j in range(-n, h+3):
        k = (j*j+2*j+1) % m
        if j <= 0:
            label = (k+floor(u-x[j])) % m
            theta[j] = ((x[j]+label+v)/m) % 1
            assert theta[j] == (k+u)/m
        else:
            theta[j] = ((x[j]+k+v)/m) % 1
        u, v = (2*u) % 1, (2*v) % 1
    assert all((m*(2*theta[j]-theta[j+1])) % 1 == 0 for j in range(-n, 0))
    direct = [x[h], 2*x[h]-x[h+1], 4*x[h]-x[h+2]]
    for lag in (1, 2):
        observed = m*(2**lag*theta[h]-theta[h+lag])
        assert (observed-direct[lag]) % 1 == 0
    return direct


def indistinguishable():
    for s, c in ((inf, F(1, 50)), (F(1, 20), inf), (F(4, 17), F(1, 100)),
                 (F(1, 19), F(1, 47)), (F(2, 31), F(1, 10)), (F(1, 5), F(0))):
        for h in (1, 2, 6, 13):
            model = bounds(h, s, c)
            scales = {F(-1), F(-1, 3), F(0), F(2, 7), F(1)}
            for target in model.values():
                if target.width >= F(1, 2):
                    scales.add(F(1, 2)/target.width)
            for a in scales:
                actual = orbit(s, c, h, a)
                for name, value in zip(NAMES, actual):
                    target = model[name]
                    assert value == target.width*a
                    distance = abs((value+F(1, 2)) % 1-F(1, 2))
                    assert distance <= target.radius(1)
                    if abs(value) == F(1, 2) or (abs(a) == 1 and target.width <= F(1, 2)):
                        assert distance == target.radius(1)


def noise():
    """Differentiate the forecast residual by unit impulses in raw scaled reads."""
    for h in (1, 2, 6, 41):
        for s, c in ((inf, 1), (2, inf), (7, 2), (3, 1), (0, 0)):
            model = bounds(h, s, c)
            factors = dict.fromkeys(NAMES, 0)
            for impulse in range(-2, h+3):
                y = {j: int(j == impulse) for j in range(-2, h+3)}
                old, new = 2*y[-2]-y[-1], 2*y[-1]-y[0]
                for key, future in zip(NAMES, (0, 2*y[h]-y[h+1], 4*y[h]-y[h+2])):
                    factors[key] += (future-model[key].predict(old, new))**2
            assert all(factors[name] == value.variance_factor() for name, value in model.items())
    a = bounds(1, curvature=1)
    assert [a[k].variance_factor() for k in NAMES] == [173, 94, 1042]
    for h in (1, 2, 4, 8, 16, 113):
        x, d, e = (bounds(h, curvature=1)[k] for k in NAMES)
        assert [x.width, d.width, e.width] == [(h*h+5*h+8)//2, (h*h+3*h+6)//2,
                                               (3*h*h+11*h+22)//2]
        assert [bounds(h, speed=1)[k].width for k in NAMES] == [h+2, h+3, 3*h+8]
        assert e.trend == 2*d.trend + x.trend


def slope_and_gaps():
    for length in (1, 4, 8, 21):
        for b in (-.162, .017, .137):
            x = lambda i: .59+i*b
            for h in (1, 3):
                for masked in (False, True):
                    w = [(i % 3 if masked else 1) for i in range(1, length+1)]
                    axis = phase(sum(a*exp(1j*(2*x(-i)-x(1-i))) for i, a in enumerate(w, 1)))
                    phi = phase(sum(a*exp(-1j*i*b) for i, a in enumerate(w, 1)))
                    if not masked:
                        assert abs(phi+b*(length+1)/2) < 1e-12
                    errors = (x(h)-axis, 2*x(h)-x(h+1)-axis, 4*x(h)-x(h+2)-3*axis)
                    theory = ((h+1)*b-phi, h*b-phi, (3*h+1)*b-3*phi)
                    assert max(abs(exp(1j*p)-exp(1j*q)) for p, q in zip(errors, theory)) < 1e-12
    # In scaled turns, the bound is sharp at the half-turn tie.
    for gap in (1, 3, 11):
        err = F(1, 40)
        slope = F(1, 10*gap)
        curvature = F(1, 4*gap*(gap+1))
        worst = 2*err+gap*slope+curvature*gap*(gap+1)/2
        assert worst < F(1, 2)
        for sign in (-1, 1):
            x, estimated = F(9, 7), F(9, 7)+sign*err
            rate = F(1, 3)
            expected = estimated+gap*(rate+sign*slope)
            for _ in range(gap):
                rate -= sign*curvature
                x += rate
            observed = x-sign*err
            assert abs(expected-observed) == worst
            assert observed % 1 + round(expected-observed % 1) == observed
            assert (x+F(1, 2)) % 1 == (x-F(1, 2)) % 1


def controls():
    m = 4
    model = bounds(1, curvature=0)
    for table, length in ((False, 31), (True, 6)):
        raw, centered = [], []
        x = lambda t: F(t, 31)
        k = lambda t: (t//6 if table else t) % m
        u = lambda t: F(pow(2, t, 9), 9) if table else 0
        theta = lambda t: ((x(t)+k(t)+u(t))/m) % 1
        d = lambda t: m*(2*theta(t)-theta(t+1))
        lift = F(0)
        for t in range(3, 3+length*m):
            args = (d(t-3), d(t-2))
            assert (d(t)-model["D"].predict(*args)) % 1 == 0
            assert (m*(4*theta(t)-theta(t+2))-model["E"].predict(*args)) % 1 == 0
            pred = model["X"].predict(*args) % 1
            lift = pred+round(lift-pred)
            assert floor(m*theta(t)-lift) % m == k(t)
            raw.append(m*theta(t))
            centered.append(m*theta(t)-lift)
            for a in range(m):
                for b in range(m):
                    label = (k(t)-a-b*t) % m
                    assert ((x(t)+a+b*t+label+u(t))/m) % 1 == theta(t)
        for r in (1, 2, 4):
            moment = lambda z: abs(sum(exp(1j*tau*r*f) for f in z)/len(z))
            if not table:
                assert moment(raw) < 1e-12 and abs(moment(centered)-1) < 1e-12
            else:
                assert moment(centered) < 1e-12


if __name__ == "__main__":
    for speed in range(7):
        for curvature in range(7):
            propagation(speed, curvature)
    print("294 speed, curvature and horizon combinations checked by exact propagation.")
    indistinguishable()
    noise()
    slope_and_gaps()
    controls()
    print("Rational pasts, circular loss, noise, slopes, gaps and regular controls verified.")
