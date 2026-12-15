"""Optional single stream from the previously frozen four-stage model."""
import sys

import numpy as np

from signals import HERE, N


def commands():
    return 2*np.random.default_rng(21363).integers(2, size=N//4)-1


def load_solver():
    sys.path.insert(0, str(HERE.parent / "pump_window"))
    from validate import selection
    import physics
    pars = selection()
    assert pars == (8, 2., 1.5)
    return physics, pars


def generate():
    physics, pars = load_solver()
    solver = physics.GPU()
    state = solver.run(physics.initial(1, 21362), pars, cycles=64)
    signs = commands()
    path = HERE / "pump.npz"
    if path.exists():
        raise FileExistsError(path)
    stored = np.empty((N, 4))
    for t in range(N):
        stored[t] = state[0]
        if t < N-1:
            sign = int(signs[t//4]) if t % 4 == 1 else 0
            state = solver.run(state, pars, sign=sign)
    assert np.isfinite(stored).all()
    np.savez_compressed(path, states=stored, signs=signs)
    print(solver.device, "stored", N, "returns")


def check_cpu():
    physics, pars = load_solver()
    from adaptive import cycle
    with np.load(HERE / "pump.npz", allow_pickle=False) as archive:
        z, signs = archive["states"], archive["signs"]
    np.testing.assert_array_equal(signs, commands())
    ix = np.array([4*i+j for i in [0, 115, 490, 1019] for j in range(4)])
    control = np.where(ix % 4 == 1, signs[ix//4], 0)
    fresh = cycle(z[ix], pars, control)
    error = abs(physics.wrap(physics.angle(fresh) - physics.angle(z[ix+1])))
    assert error.max() < .002
    print("Maximum independent one-step phase discrepancy:", error.max())


if __name__ == "__main__":
    from study import lock
    lock()
    if "--generate" in sys.argv:
        generate()
    check_cpu()
