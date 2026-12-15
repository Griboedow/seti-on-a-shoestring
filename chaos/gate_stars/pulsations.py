"""Exploratory Beta Pictoris controls on the saved primary photometry."""
from survey import HERE, FLUXES, SIZES, audit, np, pd, pin, score, store
import argparse

TIC = 270577175
FREQ = np.array([47.438928, 53.691744, 50.491833, 54.23744, 39.06304, 46.54302,
                 48.91878, 43.52779, 47.28386, 57.45209, 34.76041, 38.12911])


def project(values, offset, fitted):
    used = np.isfinite(values[0])
    angles = 2*np.pi*np.flatnonzero(used)[:, None]*(FREQ+offset)/720.
    design = np.column_stack((np.ones(int(used.sum())), np.cos(angles), np.sin(angles)))
    coeff = np.linalg.lstsq(design, values[:, used].T, rcond=None)[0]
    model = (design@coeff).T
    result = values.copy()
    result[:, used] = model if fitted else values[:, used]-model+coeff[0, :, None]
    assert (result[:, used] > 0).all()
    return result


def run(create=False):
    pin()
    with np.load(HERE/f"tic_{TIC}.npz", allow_pickle=False) as f:
        sections = np.split(f["flux"].astype(float), np.cumsum(SIZES)[:-1], axis=1)
    rows = []
    for label, offset, fitted in (("oscillations", 0., True), ("residual", 0., False),
                                  ("minus", -0.37, False), ("plus", 0.37, False)):
        rows.append(audit(TIC, [project(x, offset, fitted) for x in sections], label))
    store(pd.DataFrame(rows), "pulsations", create)
    for row in rows:
        for kind in ("local", "gaussian"):
            scores = [score(row, colour, kind, stage) for colour in FLUXES for stage in ("B", "C")]
            print(row["test"], kind, np.round(scores, 5), round(min(scores), 5))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    run(parser.parse_args().create)
