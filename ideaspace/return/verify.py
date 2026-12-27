"""Reproduce the calendar offline and cross-check projected displacements."""

import json

import numpy as np
import pandas as pd
from geometry import ROOT, T0, YEAR, ephemeris, field, projection, read, run
from motion import assess, make_orbit, track


def unit_motion(r, side, t, observer):
    # Propagate each star on its own tangent plane before normalizing the direction.
    a, d = np.radians([r["ra_" + side], r["dec_" + side]])
    east = np.array([-np.sin(a), np.cos(a), 0])
    north = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    axis = np.cross(east, north)
    motion = r["pmra_" + side] * east + r["pmdec_" + side] * north
    mas = np.radians(1 / 3.6e6)
    x = axis + mas * ((T0 + t[:, None] / YEAR) * motion - observer * r["parallax_" + side])
    return x / np.linalg.norm(x, axis=1)[:, None]


def check_geometry(pairs, events):
    refs = pairs.set_index(["source_id_f", "source_id_b"])
    earth, _ = make_orbit()
    errors = []
    for e in events.itertuples():
        r = refs.loc[(e.front, e.back), :]
        t = np.array([e.day1, e.day2])
        observer = ephemeris(t)
        delta = unit_motion(r, "b", t, observer) - unit_motion(r, "f", t, observer)
        xy = np.degrees(delta @ projection(r)[:2].T) * 3.6e6 / r.parallax_f
        errors.append(np.linalg.norm(xy[1] - xy[0]))
        # Independent dense moving-patch check in complex coordinates.
        times = e.day2 + np.linspace(-30, 30, 6001)
        pos = track(r, times, earth) @ np.array([1, 1j])
        initial = track(r, e.day1, earth) @ np.array([1, 1j])
        for kind, mass in [("mid", 0.5), ("low", 0.1)]:
            phase = (times - e.day1) * (2 * np.pi / YEAR) * np.sqrt(mass / abs(initial) ** 3)
            for tag, sign in [("ccw", 1), ("cw", -1)]:
                dist = abs(pos - initial * np.exp(1j * sign * phase)).min()
                best = getattr(e, kind + "_" + tag)
                assert -0.000001 <= dist - best <= 0.0002
                assert (dist <= 0.05) == (best <= 0.05)
    print("Maximum independent projection miss (au)", max(errors))
    assert max(errors) < 0.001


def verify():
    receipt = json.loads((ROOT / "queries.json").read_text())
    assert len(receipt) == 7 and all(row["selected"] for row in receipt)
    assert len(read("field")) == sum(row["selected"] for row in receipt[1:]) == 14002
    assert len(read("foreground")) == receipt[0]["selected"] == 2106
    m = field()
    e = run(m, 3)
    daily = run(m, 1)
    assert len(m) == 1052 and len(e) == 160 and e.front.nunique() == 87
    assert len(e.drop_duplicates(["front", "back"])) == 132
    out = assess(m, e)
    published = pd.read_csv(ROOT / "returns.csv")
    for a, b in [(e, daily), (out, published)]:
        pd.testing.assert_frame_equal(a[["front", "back"]], b[["front", "back"]], check_exact=True)
        pd.testing.assert_frame_equal(a, b, rtol=1.0e-6, atol=1.0e-5)
    assert (e.drift > 0.05).all() and (out.stable == 256).sum() == 153
    low_chord = (
        2 * e.radius * abs(np.sin(np.pi * (e.day2 - e.day1) / YEAR * np.sqrt(0.1 / e.radius**3)))
    )
    assert (low_chord <= 0.05).sum() == 10 and (e.drift < 0.10).sum() == 6
    for kind, count in [("mid", 43), ("low", 101)]:
        assert (out[[kind + "_ccw", kind + "_cw"]].min(axis=1) <= 0.05).sum() == count
    check_geometry(m, out)
    print("Verified 160 crossings, calendar, 40,960 perturbations and 640 moving-cloud tests.")


if __name__ == "__main__":
    verify()
