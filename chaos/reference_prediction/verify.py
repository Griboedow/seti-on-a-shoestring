"""Offline checks. Optional --cache regenerates everything from the original observations."""
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
import archive
import survey
import laser
import stress
import injections
from predict import HERE, SCR, compare, pin, summary, depth
from archive import STARS


def check_lab(cache):
    pin("lab_lock.json", laser.LAB)
    full = pd.read_csv(HERE/"laboratory.csv")
    comparison = pd.read_csv(HERE/"comparison.csv")
    assert len(full) == (laser.N+3)*8 and len(comparison) == 4
    rng = np.random.default_rng(4281)
    with np.load(HERE/"errors.npz") as errors:
        if cache:
            raw, processed, traces = laser.run()
            compare("laboratory", raw)
            compare("comparison", processed)
            for key, trace in traces.items():
                np.testing.assert_allclose(errors[key], trace, atol=1e-8)
            metrics, payload = stress.assess()
            compare("ordinary", metrics)
            compare("packets", payload)
            compare("photons", stress.photons())
        for row in comparison.itertuples():
            subset = full[(full.horizon == row.horizon) & (full.stage == row.stage) & (full.sigma == .01)]
            null = subset[(subset.seed >= 0) & subset.chosen]
            assert len(null) == 39 == null.seed.nunique() and null.mismatch.max() < .05
            a, b, known = [errors[f"h{row.horizon}_{row.stage}_{key}"] for key in ("local", "linear", "known")]
            for vec, family in ((a, "local"), (b, "linear")):
                rec = subset[(subset.seed == -1) & (subset.family == family)].iloc[0]
                for key, value in summary(vec).items():
                    np.testing.assert_allclose(value, rec[key])
            np.testing.assert_allclose([row.local, row.linear, row.known, row.random],
                                       [depth(a), depth(b), depth(known), null.d10.median()])
            assert row.near == int((null.d10 <= row.local).sum())
            assert row.passed == (row.local <= .8*min(row.linear, row.random) and row.near <= 1)
            np.testing.assert_allclose(laser.paired(a, b, rng), [row.difference_low, row.difference_high])
    packets = pd.read_csv(HERE/"packets.csv")
    t = packets[packets.depth == .10].groupby("model").errors.sum().to_dict()
    assert t == {"log8": 73, "map8": 15}


def check_sky(cache):
    sample = pd.read_csv(HERE/"sample.csv")
    assert len(sample) == sample["product"].nunique() == 15
    assert sample.bytes.sum() == 68955840
    lists = pd.read_csv(HERE/"listings.csv")
    for record in lists.itertuples():
        chosen = sample[sample.kic == record.kic]
        assert chosen["index"].tolist() == [0, record.count//2, record.count-1]
        assert chosen["product"].is_monotonic_increasing and chosen.stage.tolist() == list("ABC")
        if cache:
            ident = str(record.kic).zfill(9)
            assert hashlib.sha256((SCR/(ident+".xml")).read_bytes()).hexdigest() == record.sha256
            rows, info = archive.products(record.kic)
            compare_row = pd.DataFrame(rows)
            pd.testing.assert_frame_equal(compare_row, chosen.reset_index(drop=True))
            assert info["sha256"] == record.sha256
    visits, models, manifests = {}, [], []
    for stage in "ABC":
        survey.check(stage)
        manifest = pd.read_csv(HERE/(stage+"_files.csv"))
        manifests.append(manifest)
        assert manifest["product"].tolist() == sample[sample.stage == stage]["product"].tolist()
        assert manifest.sha256.str.fullmatch("[0-9a-f]{64}").all()
        contents = survey.series(stage)
        for r in manifest.itertuples():
            t = contents[f"{r.kic}_time"]
            good = np.isfinite(t)
            assert len(t) == 8192 and good.sum() == r.good and np.all(np.diff(t[good]) > 0)
            for key in survey.CHANNELS:
                y = contents[f"{r.kic}_{key}"]
                assert np.array_equal(np.isfinite(y), good) and min(y[good]) > 0
        if cache:
            meta, obs = archive.fetch(stage, False)
            compare(stage+"_files", meta)
            for key, z in obs.items():
                np.testing.assert_array_equal(contents[key], z)
            with np.load(HERE/(stage+"_quality.npz")) as q:
                for key, flags in survey.quality(stage).items():
                    np.testing.assert_array_equal(q[key], flags)
        params, result, data = survey.measure(stage)
        compare("receivers" if stage == "A" else stage+"_receivers", params)
        compare("forecast" if stage == "A" else stage+"_test", result)
        if stage != "A":
            visits[stage] = data
            models.append(params.assign(stage=stage))
    manifests = pd.concat(manifests)
    assert manifests.good.sum() == 116156 and manifests.sha256.nunique() == 15
    for _, obs in manifests.groupby("kic"):
        assert np.all(obs.end.to_numpy()[:-1] < obs.start.to_numpy()[1:])
    result, nulls = survey.reference(visits)
    compare("results", result)
    compare("phase_null", nulls)
    f = pd.concat(models)
    f = f[f.horizon == 1]
    assert f[(f.channel == "sap") & (f.family == "linear")].n.sum() == 69129
    d = f.pivot(index=["kic", "stage", "channel"], columns="family", values="d10")
    assert (d.linear < d.local).sum() == 18 and not (d.local <= .8*d.linear).any()
    assert not result.passed.any()
    trials = pd.read_csv(HERE/"injections.csv")
    assert len(trials) == 360
    counts = trials.groupby(["kic", "mode", "depth"], as_index=False).agg(
        trials=("passed", "size"), passed=("passed", "sum"), correct=("period_ok", "sum"),
        aligned=("aligned", "sum"))
    compare("sensitivity", counts)
    if cache:
        detail, summary_frame = injections.trials()
        compare("injections", detail)
        compare("sensitivity", summary_frame)


def verify(cache):
    pin("outputs.json", json.loads((HERE/"outputs.json").read_text()).keys())
    check_lab(cache)
    check_sky(cache)
    print("Verified laser contrasts, five fixed sky forecasts, validation predictions and control draws.")
    if cache:
        print("All 39 random hosts, laboratory controls, 15 FITS reductions and 360 sky trials rerun.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", action="store_true")
    if not __debug__:
        raise SystemExit("Assertions required for verification")
    verify(parser.parse_args().cache)
