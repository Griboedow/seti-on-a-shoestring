"""Offline audit of the work inequalities, including independent linear propagators."""
import json

import numpy as np
from scipy.linalg import expm

from bound import HERE, SOURCE, calculate, decay, verify_hashes


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=2e-10, atol=2e-12)


def audit(states, report, s, a):
    # Work in displacement and actual velocity until the final energy conversion.
    z0, z1, ends = states
    w, t = 2*np.pi, 4*s
    base = w*w/2
    m = expm(t*np.array([[0., 1.], [-4*w*w, -1.6*a/s]]))
    scale = np.diag([1., 2*w])
    norm_map = np.linalg.solve(scale, m @ scale)
    close(norm_map, decay(s, a))
    retain = np.linalg.eigvalsh(norm_map.T @ norm_map)[-1]
    close(retain, report["max_energy_retained"])
    assert 0 < retain < 1 and report["starts"] == len(z0) == 8192

    def energies(z):
        x, dx, y, dy = (z * [1, w, 1, 2*w]).T
        return (dx**2 + (w*x)**2)/2, (dy**2 + (2*w*y)**2)/2

    def remaining(z):
        y, dy = m @ scale @ z[:, 2:].T
        return (dy**2 + (2*w*y)**2)/2

    x0, y0 = energies(z0)
    x1, y1 = energies(z1)
    e0 = x0 + y0
    out0, out1 = remaining(z0), remaining(z1)
    assert np.all(out0 <= retain*y0 + 1e-12) and np.all(out1 <= retain*y1 + 1e-12)
    close(e0.mean()/base, report["mean_initial"])
    close((y0+y1-out0-out1).mean()/base, report["mean_known_loss"])

    for name, sign, end in zip(("zero", "plus", "minus"), (0, 1, -1), ends):
        row = report[name]
        e3 = sum(energies(end))
        signed = (e3 - x0 - out0) + (y1 - out1)
        floor = np.clip(signed, 0, None)
        low = np.clip(.99**2*(e3+y1-retain*y1) - 1.01**2*(x0+retain*y0), 0, None)
        assert np.all(low <= floor + 1e-11)
        close((e3-e0).mean()/base, row["mean_storage_change"])
        close(signed.mean()/base, row["mean_net_floor"])
        close(floor.mean()/base, row["mean_positive_floor"])
        close(low.mean()/base, row["mean_stress_floor"])
        if not sign:
            assert "ratio" not in row
            continue

        f = w + sign*.995*np.pi/(32*t)
        prop = expm(t*np.array([[0., 1.], [-f*f, 0.]]))
        # A quadratic form gives the positive jump for every initial direction.
        rot = np.diag([1., 1/w]) @ prop @ np.diag([1., w])
        on = (f*f-w*w)/(w*w)*np.diag([1., 0.])
        off = -rot.T @ on @ rot
        close(on+off, rot.T @ rot - np.eye(2))
        positive = on if sign > 0 else off
        coeff = max(w*w/(f*f), f*f/(w*w)) - 1
        assert np.linalg.eigvalsh(positive)[-1] <= coeff + 1.e-12
        command = base*np.einsum("ni,ij,nj->n", z1[:, :2], positive, z1[:, :2])
        assert np.all(command <= coeff*x1 + 1.e-12)
        xi, vi = prop @ np.diag([1., w]) @ z1[:, :2].T
        net = ((w*xi)**2 + vi**2)/2 - x1
        close(net.mean()/base, row["mean_command_net"])
        close(command.mean()/base, row["mean_command_positive"])
        ceiling = coeff*e0
        close(ceiling.mean()/base, row["mean_regular_ceiling"])
        close(coeff*x0.mean()/base, row["mean_regular_x_ceiling"])
        passed = True
        for prefix, lo, hi in (("", floor, ceiling), ("stress_", low, 1.01**2*ceiling)):
            close(lo.mean()/hi.mean(), row[prefix+"ratio"])
            count = np.count_nonzero(lo > 100*hi)
            assert count == row[prefix+"above_100"]
            passed &= lo.sum() > 100*hi.sum() and count*20 >= 19*len(e0)
        assert bool(passed) == row["passes"]


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so all audit assertions execute.")
    verify_hashes("result_lock.json")
    saved = json.loads((HERE / "results.json").read_bytes())
    computed = calculate()
    with np.load(SOURCE, allow_pickle=False) as data:
        for key, s, a in (("original", 1, 1), ("selected", 8, 2)):
            report = saved[key]
            audit([data[f"{key}_z{i}"] for i in (0, 1, 3)], report, s, a)
            for name, value in report.items():
                fresh = computed[key][name]
                if isinstance(value, dict):
                    assert value.keys() == fresh.keys()
                    for field in value:
                        close(fresh[field], value[field])
                else:
                    close(fresh, value)
            print(key, {sign: report[sign]["passes"] for sign in ("plus", "minus")})
    print("Verified both designs and all three branches from archived endpoints.")


if __name__ == "__main__":
    main()
