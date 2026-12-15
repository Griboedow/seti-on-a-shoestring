"""Reproduce the bounds without downloading observations or ephemerides."""
import csv
import json
from itertools import product
from math import hypot, isclose, pi, sqrt

from calculate import (AU, C, D, DISTANCES, FEATURE, HERE, KPC, MAS, NU, SCREENS,
                       WAVE, ray, results)

saved = json.loads((HERE / "bounds.json").read_text(encoding="utf-8"))
actual = results()


def compare(stored, computed):
    if isinstance(stored, dict):
        assert stored.keys() == computed.keys()
        for key in stored:
            compare(stored[key], computed[key])
    elif isinstance(stored, list):
        assert len(stored) == len(computed)
        for a, b in zip(stored, computed):
            compare(a, b)
    else:
        assert isclose(stored, computed, abs_tol=1e-6, rel_tol=1e-8), (stored, computed)


compare(saved, actual)
# Recover excess length using stable rationalized geometric differences for each leg.
for x, t, g, d in product(SCREENS, (448, 528, 608), (1.0, .5, .1), DISTANCES):
    r = ray(x, t, g, d*KPC)
    q = r["q_au"] * AU
    legs = (d*KPC*x, d*KPC*(1-x))
    length = sum(q*q/(hypot(q, leg) + leg) for leg in legs)
    assert isclose(length/C, t*g*1e-6, rel_tol=1e-11)
    assert isclose(r["q_over_fresnel"]**2, 4*pi*NU*t*g*1e-6)
    assert q <= sqrt(C*t*g*1e-6*d*KPC/2) * (1 + 1e-12)
    reverse = ray(1-x, t, g, d*KPC)
    assert isclose(r["source_mas"], reverse["observer_mas"])
    for name in ("source", "observer"):
        angle = r[name + "_mas"]/MAS
        assert isclose(angle*r[name + "_one_rad_km"]*1e3*2*pi/WAVE, 1)
        L = r[name + "_fresnel_crossing_au"] * AU
        assert isclose(L*angle, sqrt(WAVE*L/(2*pi)))

# Check the velocity inequality directly on either side of the analytic crossing.
feature = actual["distinct_ms_feature"]
assert 0.8289 < feature["x_max"] < 0.8291
assert feature["x_max_corner_ranges"]["2"][1] < .945
for x, ok in ((.055, True), (.5, True), (.945, False),
              (feature["x_max"]-.00001, True), (feature["x_max"]+.00001, False)):
    velocities = []
    for _, t_ms, _, rate, _ in FEATURE:
        offset = ray(x, t_ms*1000)["q_au"]*AU
        velocities.append(C*D*x*(1-x)*(rate*1e-6/86400)/offset/1e3)
    ceiling = (1-x)*(feature["sky_change_kms"] + feature["margin_kms"])
    assert (abs(velocities[1]-velocities[0]) <= ceiling) == ok

# Local aggregate, read only. The reported counts refer to the same test pulses.
with (HERE.parent / "reference_age" / "age.csv").open(newline="", encoding="utf-8") as f:
    rows = [r for r in csv.DictReader(f) if r["age_bin"] in ("30-60", "60-90", "90+")]
assert len(rows) == 6 and {r["mjd"] for r in rows} == {"58245", "58298"}
assert [sum(int(r[k]) for r in rows) for k in ("n", "stale", "fresh")] == [744, 334, 618]
print("OK: 81 ray cases, endpoint phases, two-epoch speed condition and 744 pulse counts.")
