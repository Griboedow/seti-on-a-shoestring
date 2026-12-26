"""Compare the two reserved W2 values against a relative W1 recovery."""
import numpy as np
import pandas as pd
from scipy.stats import norm

from archive import FMT, ROOT
from transfer import infrared, LATE

N = 16384


def model(x):
    h, k, l, m, *late = x
    return m+(np.array(late)-l)*(k-m)/(h-l)


def gradient(x):
    h, k, l, m, *late = x
    r = (np.array(late)-l)/(h-l)
    ratio = (k-m)/(h-l)
    return np.column_stack([-r*ratio, r, (r-1)*ratio, 1-r, ratio*np.eye(len(late))])


def main():
    anchors = pd.read_csv(ROOT/'anchors.csv')
    predicted = pd.read_csv(ROOT/'w2_forecast.csv')
    archive = infrared()
    held = archive[archive.band == 'W2'].set_index('date').loc[LATE]
    center = np.r_[anchors.value, predicted.w1]
    sigma = np.r_[anchors.error, predicted.e1]
    target = held.y.values
    error = held.err.values
    forecast = model(center)
    np.testing.assert_allclose(forecast, predicted.expected, atol=1e-4)
    jacobian = gradient(center)
    numerical = np.column_stack([(model(center+d)-model(center-d))/.002
                                 for d in .001*np.eye(len(center))])
    np.testing.assert_allclose(numerical, jacobian, atol=1e-7)
    noise = jacobian*sigma
    covariance = noise @ noise.T+np.diag(error**2)
    sd = np.sqrt(np.diag(covariance))
    rho = covariance[0, 1]/np.prod(sd)
    threshold = norm.ppf(1.-.05/4.)*sd
    allowed = threshold+predicted.tolerance90.values
    delta = target-forecast
    rows = pd.DataFrame(dict(year=LATE, expected=forecast, measured=target,
                             measurement_error=error, residual=delta, sigma=sd, correlation=rho,
                             threshold90=allowed, threshold50=threshold+predicted.tolerance50.values,
                             passed90=abs(delta) <= allowed))
    print(rows.round(4).to_string(index=False))
    rows.to_csv(ROOT/'w2.csv', index=False, float_format=FMT)
    rng = np.random.default_rng(411213)
    x = center[:, None]+sigma[:, None]*rng.standard_normal((len(center), N))
    jittered_prediction = model(x)
    constant = forecast[:, None]+error[:, None]*rng.standard_normal((len(held), N))
    changed = (x[0] <= x[2]) | (x[1] <= x[3])
    cases = []
    for offset in (0., -.25, .25, -.5, .5):
        observed = constant+offset*(center[1]-center[3])
        failed = (abs(observed-jittered_prediction) > allowed[:, None]).any(axis=0)
        cases.append(dict(offset=offset, draws=N, wrong_direction=changed.sum(),
                          any_miss=failed.sum(), both_miss=np.sum(
                              (abs(observed-jittered_prediction) > allowed[:, None]).all(axis=0))))
    table = pd.DataFrame(cases)
    print(table.to_string(index=False))
    table.to_csv(ROOT/'w2_noise.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
