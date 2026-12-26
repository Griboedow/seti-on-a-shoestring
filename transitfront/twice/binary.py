"""Fit two ordinary models on early I, without opening the test photometry."""
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.optimize import brentq, differential_evolution, least_squares
from search import ROOT, load, windows, summary

STAR = 'OGLE-SMC-ECL-08705'
SECOND = .5075
SOFT = .075
LOW_ORDER, HIGH_ORDER = 48, 192


def axes(q, fill):
    """Approximate a single Roche surface by a triaxial ellipsoid."""
    l1 = brentq(lambda x: -1/x**2 + q/(1-x)**2 - q + (1+q)*x, .01, .99)
    front = l1*fill

    def potential(r, x, z):
        return 1/r + q*(1/np.sqrt(1-2*x+r*r) - x - 1) + (1+q)*(r*r-z*z)/2

    omega = potential(front, front, 0)
    back, side, pole = [brentq(lambda r: potential(r, a*r, b*r)-omega, .001, front)
                        for a, b in [(-1, 0), (0, 0), (0, 1)]]
    return np.array([.5*(front+back), side, pole])


def shapes(params):
    r1, r2 = params[5:7]
    if len(params) == 7:
        return np.full(3, r1), np.full(3, r2)
    q = params[7]
    return axes(q, r1), axes(1/q, r2)


def project(radii, s, c, cosi):
    """Return horizontal half width, vertical shear and conditional half height."""
    a, b, d = radii**2
    xx = s*s*a + c*c*b
    xy = s*c*cosi*(a-b)
    yy = cosi**2*(c*c*a+s*s*b) + (1-cosi**2)*d
    return np.sqrt(xx), xy/xx, np.sqrt(yy-xy**2/xx)


@lru_cache(maxsize=4)
def rule(order):
    return np.polynomial.legendre.leggauss(order)


def blocked(back, front, dx, dy, limb, order):
    """Projected blocked area in units of mean intensity. Integrate vertically first."""
    wa, ma, ha = back
    wb, mb, hb = front
    low, high = np.maximum(-wa, dx-wb), np.minimum(wa, dx+wb)
    covered = low < high
    result = np.zeros_like(dx)

    def column(x):
        return x[covered, None]

    x, w = rule(order)
    span = column(high-low)*.5
    x = column(low)+(x+1)*span
    ra = np.sqrt(np.maximum(0., 1-(x/column(wa))**2))
    rb = np.sqrt(np.maximum(0., 1-((x-column(dx))/column(wb))**2))
    rel = (column(dy)+(x-column(dx))*column(mb)-x*column(ma))/column(ha)
    fb = rb*column(hb/ha)
    lo = np.clip(rel-fb, -ra, ra)
    hi = np.clip(rel+fb, -ra, ra)

    def primitive(y):
        angle = np.arcsin(np.clip(y/np.maximum(ra, 1e-14), -1, 1))
        return .5*(y*np.sqrt(np.maximum(0., ra**2-y**2)) + ra**2*angle)

    slices = ((1-limb)*(hi-lo)+limb*(primitive(hi)-primitive(lo)))/(1-limb/3)
    result[covered] = (slices @ w)*span[:, 0]*ha[covered]
    return result


def predict(phase, params, order=LOW_ORDER):
    cosi, shift, limb, light1, light2 = params[:5]
    theta = 2*np.pi*(phase-shift)
    s, c = np.sin(theta), np.cos(theta)
    radii = shapes(params)
    projections = [project(r, s, c, cosi) for r in radii]
    flux = np.zeros(len(phase))
    for j, (intensity, r, proj) in enumerate(zip((light1, light2), radii, projections)):
        # Each projected ellipse is centrally symmetric. Reversing both sky
        # coordinates leaves the intersection with its companion unchanged.
        area = np.pi*proj[0]*proj[2]
        mask = c >= 0 if j == 0 else c < 0
        area[mask] -= blocked(tuple(z[mask] for z in proj),
                              tuple(z[mask] for z in projections[1-j]),
                              s[mask], cosi*c[mask], limb, order)
        flux += intensity*area/(np.pi*r[1]*r[2])
    return flux


def analytic_test():
    r = .3
    d = np.linspace(0., 2*r, 51)
    p = np.arcsin(d)/(2*np.pi)
    expected = (2*r*r*np.arccos(d/(2*r)) - .5*d*np.sqrt(np.maximum(0, 4*r*r-d*d)))
    expected = 1 - .6*expected/(np.pi*r*r)
    test = predict(p, [0., 0., 0., .6, .4, r, r], HIGH_ORDER)
    assert np.max(abs(test-expected)) < 5e-6
    print('Uniform spheres max absolute error', np.max(abs(test-expected)))
    # An equal-size, exactly central occultation removes one whole disk.
    p = np.array([0., .5])
    test = predict(p, [0., 0., .8, .6, .4, r, r], HIGH_ORDER)
    assert np.allclose(test, [.4, .6], atol=5e-6)
    return True


def fit(data, model, seed):
    bounds = [(0., np.cos(np.deg2rad(75))), (-.015, .015), (0., .9), (.01, 1.2), (.01, 1.2)]
    bounds += [(.06, .46)]*2 if model == 'sphere' else [(.2, .96)]*2+[(.2, 5.)]

    if model == 'equal':
        bounds = bounds[:2] + bounds[3:7]

    def full(p):
        return np.r_[p[:2], .4, p[2:], 1.] if model == 'equal' else p

    def error(p):
        return predict(data[:, 1], full(p))-data[:, 2]

    def cost(p):
        return np.sum(np.sqrt(1+(error(p)/SOFT)**2)-1)

    start = differential_evolution(cost, bounds, seed=seed, workers=1, popsize=8, maxiter=100,
                                   polish=False, tol=1e-6)
    better = least_squares(error, start.x, bounds=np.array(bounds).T, loss='soft_l1',
                           f_scale=SOFT, max_nfev=250, diff_step=2e-5)
    print(model, seed, cost(better.x), full(better.x), flush=True)
    return cost(better.x), full(better.x)


def main():
    analytic_test()
    data = next(x for key, tag, x in load(False) if key == STAR and tag == 'early')
    assert len(data) == 947
    grid = np.arange(1000)/1000
    curves = dict(phase=grid)
    models = []
    for model in ['sphere', 'tide', 'equal']:
        cost, params = min((fit(data, model, seed) for seed in [178, 479]),
                           key=lambda record: record[0])
        # Subsequent checks use the rounded, frozen parameters as well.
        params = np.round(params, 9)
        curves[model] = predict(grid, params, HIGH_ORDER)
        delta = np.max(abs(curves[model]-predict(grid, params)))
        r, s = shapes(params)
        row = dict(zip('cosi shift limb light1 light2 r1 r2 ratio'.split(), params))
        pts = params[1]+np.array([0., .5, .25])
        a, b, q = predict(pts, params, HIGH_ORDER)
        mock = data.copy()
        mock[:, 2] = predict(data[:, 1], params, HIGH_ORDER)
        f = summary(windows(mock, SECOND))['f0']
        models.append(dict(model=model, **row, cost=cost, inclination=np.degrees(np.arccos(params[0])),
                        a1=r[0], b1=r[1], c1=r[2], a2=s[0], b2=s[1], c2=s[2],
                        convergence=delta, exact1=a, exact2=b, quadrature=q,
                        exact_f0=1-(a+b)/q, early_f0=f))
    frame = pd.DataFrame(models)
    print(frame.T)
    frame.to_csv(ROOT/'models.csv', index=False, float_format='%.10g')
    pd.DataFrame(curves).to_csv(ROOT/'forecasts.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    main()
