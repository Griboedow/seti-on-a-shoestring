"""Inject light into observed PDC photometry, then repeat filtering and selection."""
import numpy as np
import pandas as pd
from scipy.constants import h, c, light_year

from geometry import LABELS, INJECT, HALF_ANGLE, DIRECTIONS, scenarios, times
from orbit import photometry, tracks
from search import (prepare, residual, centered, get_weights, eligible, CLIP, SEGMENTS, pvalue,
                    distribution, SEED)
from sources import CACHE

RATIOS = [0., .001, .003, .01, .03, .10]


def power_scale(ratio, flux):
    # Monochromatic 700 nm example with one detected electron per incident
    # photon, a clear 0.95 m diameter and a uniform cone. No throughput model.
    irradiance = flux * ratio * h*c / 700.e-9 / (np.pi*(.95/2)**2)
    solid_angle = 2*np.pi*(1.-np.cos(np.radians(HALF_ANGLE)))
    return irradiance * (40.*light_year)**2 * solid_angle


def beam_floor():
    s = scenarios()
    _, path = tracks()
    disp = path(times())
    rows = []
    for direction, (rear, fore) in zip(LABELS, DIRECTIONS):
        distance = np.max(np.linalg.norm(disp[:, fore]-disp[:, rear], axis=1))
        radius = s["radius"][-1, fore]
        rows.append(dict(direction=direction, largest_separation_au=distance,
                         receiver_radius_au=radius,
                         minimum_half_angle_deg=np.degrees(np.arcsin(radius/distance))))
    pd.DataFrame(rows).to_csv("receiver_sizes.csv", index=False, float_format="%.9g")


def main():
    q = photometry()
    t, raw, mask, scatter, parts = prepare()
    with np.load(CACHE / "geometry.npz") as g:
        base_mask = (q["SAP_QUALITY"] == 0) & np.isfinite(q["PDCSAP_FLUX"]) & np.isfinite(q["time"]) & g["safe"]
    weight = get_weights()
    good = np.flatnonzero(eligible(weight, mask, parts))
    with np.load(CACHE / "injection_masks.npz") as record:
        truth = record["visible"]
    flux = q["PDCSAP_FLUX"].copy()
    baseline = np.median(flux[mask])
    calibration = []
    for key in SEGMENTS:
        with np.load(CACHE / (key + "_null.npz")) as d:
            calibration.append({k: d[k][...,good] for k in ["mean","sd","total","z","null"]})
    trials = []
    # Keep search calibration fixed at the pre-injection empirical null.
    # Perform injections before the rolling baseline and clipping, then
    # recompute the scores for every eligible direction, including rivals.
    templates = weight[good]
    for j, index in enumerate(good):
        for draw in range(INJECT):
            on = np.unpackbits(truth[draw, index], count=len(t)).astype(bool)
            for ratio in RATIOS:
                added = ratio * baseline
                injected = flux.copy()
                injected[on] += added
                signal, valid, sigma = residual(injected, base_mask)
                assert np.array_equal(valid, mask)
                clipped = np.clip(signal, -CLIP*sigma, CLIP*sigma)
                results = []
                duty = []
                for block, dist in zip(parts, calibration):
                    values = centered(clipped, valid, block)
                    score = (templates @ values) / np.sqrt(dist["total"])
                    z = (score - dist["mean"]) / dist["sd"]
                    results.append(z)
                    duty.append(int(np.sum((on & mask)[block[0].start:block[-1].stop])))
                    if ratio == 0:
                        np.testing.assert_allclose(z, dist["z"], atol=1e-8)
                choice = int(np.argmax(results[0]))
                p = pvalue(calibration[1]["null"][:, j], results[1][j])
                retest = {}
                if ratio in (.01, .03):
                    recal = [distribution(templates, clipped, valid, block, SEED+50+h, n=1999)
                             for h, block in enumerate(parts)]
                    new_pick = int(np.argmax(recal[0]["z"]))
                    new_p = pvalue(recal[1]["null"][:, j], recal[1]["z"][j])
                    retest = dict(new_choice=LABELS[good[new_pick]], new_p=new_p,
                                  recalibrated_recovery=int(new_pick == j and new_p < .05))
                trials.append(dict(direction=LABELS[index], scenario=draw, ratio=ratio,
                                   early_samples=duty[0], late_samples=duty[1], chosen=LABELS[good[choice]],
                                   early_z=results[0][j], late_z=results[1][j], correct=choice == j,
                                   p_at_truth=p, significant=p < .05, recovered=(choice == j and p < .05),
                                   **retest))
        print("Finished", LABELS[index], flush=True)
    table = pd.DataFrame(trials)
    table.to_csv("injections.csv", index=False, float_format="%.9g")
    grouped = table.groupby("ratio").agg(tests=("scenario", "size"), chosen=("correct","sum"),
                                           passed_if_known=("significant","sum"), recovered=("recovered","sum"))
    grouped["fraction"] = grouped.recovered / grouped.tests
    grouped["recalibrated"] = table.groupby("ratio").recalibrated_recovery.sum(min_count=1)
    grouped["idealized_watts"] = power_scale(grouped.index.to_numpy(), baseline)
    grouped.to_csv("recovery.csv", float_format="%.9g")
    print(grouped.to_string())
    beam_floor()


if __name__ == "__main__":
    main()
