"""Audit memberships, locked settings, all decisions and one end-to-end TESS example."""
import json
import sys
import numpy as np
import pandas as pd
from slots import HERE, PANELS, verdict, evaluate, flux, schedule, depth, events
from survey import PLAN, FROZEN, pin, panel, library, learn, schedule_for
from challenge import CASES, SIGMA, sample_keys, aligned_results, stats


def table(stem):
    return pd.read_csv(HERE/(stem+".csv"))


def event_check(t):
    assert (t[["down","up","bad"]] >= 0).all().all()
    assert ((t.down+t.up+t.bad) <= t.complete).all()
    passed = ((t.complete >= 64) & (t.down >= .2*t.complete) & (t.down <= .75*t.complete)
              & ((t.down-t.up) >= .15*t.complete) & (t.bad < .1*t.complete))
    assert np.array_equal(passed, t.signal)


def sample():
    pin("plan.json", PLAN)
    pin("lock.json", FROZEN)
    models = json.loads((HERE/"models.json").read_text())
    all_rows = []
    for stage in "ABC":
        p = panel(stage)
        tab = table(stage).assign(stage=stage)
        assert sorted(models) == sorted(p) and tab.TICID.tolist() == sorted(map(int,p))
        for r in tab.to_dict("records"):
            key = str(r["TICID"])
            assert (r["group"], r["sector"]) == (p[key]["group"], p[key]["sector"])
            assert (r["status"] == "no_model") == (models[key] is None)
            assert r["status"] in ("ok", "gap", "no_model")
            if r["status"] == "ok":
                assert r["n"] >= max(r["slots"], r["quiet"], 64)
                assert r["slots"] >= r["complete"]
                assert all(r[k] == v for k,v in verdict(r).items())
            else:
                assert pd.isna(r["n"]) and not any(r[k] for k in ("timed","nonlinear","covered","signal"))
        all_rows.append(tab)
    t = pd.concat(all_rows, ignore_index=True)
    ok = t[t.status == "ok"].copy()
    event_check(ok)
    assert t.status.value_counts().to_dict() == {"ok":834, "gap":6, "no_model":120}
    assert ok[["n","slots","complete","down","up","bad"]].sum().tolist() == [
        9898759, 698341, 697057, 739, 999, 1567]
    assert not t[["timed","nonlinear","signal"]].any().any()
    assert t.groupby("stage").covered.sum().tolist() == [279,255,260]
    q = t[t.groupby("TICID").covered.transform("all")]
    assert q.groupby("group").TICID.nunique().to_dict() == {"active":103, "hosts":138}
    validation = q[q.stage != "A"]
    assert (validation.at_local < validation.at_linear).sum() == 48
    scheduled = q[["all_local","all_linear","even_local","even_linear"]].min(axis=1)
    gain = 1-q.at_local/scheduled
    assert np.isclose(gain.groupby(q.TICID).min().max(), .066729, atol=1e-6)
    assert np.isclose((1-validation.at_local/validation.all_local).median(), .011442, atol=1e-6)
    return models, ok


def challenges(ok):
    injected = table("aligned")
    fields = ["TICID","stage"]
    assert not injected.duplicated(fields+["case","depth"]).any()
    assert set(zip(injected.case,injected.depth)) == set(CASES)
    assert len(injected) == len(ok)*len(CASES)
    event_check(injected)
    cross = injected.merge(ok[fields+["complete","bad"]], on=fields, validate="m:1")
    assert len(cross) == len(injected)
    assert (cross.complete_x == cross.complete_y).all() and (cross.bad_x == cross.bad_y).all()
    result = aligned_results(injected)
    pd.testing.assert_frame_equal(table("dimming_sensitivity"), result)
    assert (result.eligible == 276).all() and result.joint.tolist() == [139,190,267,275,18,266]
    rx = table("reacquisition")
    assert not rx.duplicated(fields+["sigma"]).any() and len(rx) == 32*2*len(SIGMA)
    assert set(rx.sigma) == set(SIGMA) and set(rx.stage) == set("BC")
    assert set(rx.TICID.astype(str)) == set(sample_keys())
    x = rx.merge(ok[fields+["group","slots"]], on=fields+["group"], validate="m:1")
    assert len(x) == len(rx) and (x["slots"] == x.sent).all()
    assert (rx.matched <= rx[["triggered","sent"]].min(axis=1)).all()
    assert (rx[["errors","read"]] >= 0).all().all() and (rx.matched == rx.errors+rx["read"]).all()
    noise = stats(rx)
    pd.testing.assert_frame_equal(table("noise"), noise, check_exact=False, rtol=2e-9)
    assert noise.matched.tolist() == [70409,34742,14684,5275]
    assert noise["read"].tolist() == [69522,34324,14481,5117]


def replay(models, ok):
    with np.load(HERE/"example.npz", allow_pickle=False) as z:
        key, x = str(z["TICID"]), z["x"]
        source = panel("A")[key]
        assert int(z["sector"]) == source["sector"] and str(z["source"]) == source["sha256"]
        if "--cache" in sys.argv:
            np.testing.assert_array_equal(x, flux(source))
    lib = library(x)
    params = learn(x, lib)
    for k,v in params.items():
        np.testing.assert_allclose(v, models[key][k], atol=1.e-10, rtol=2.e-6)
    data, pred = schedule_for(x, lib, params, "discovery")
    ref = ok[(ok.TICID == int(key)) & (ok.stage == "A")].iloc[0]
    for k,v in evaluate(data, pred, params).items():
        np.testing.assert_allclose(v, ref[k], atol=1.e-10, rtol=2.e-6)
    t = data["t"][pred["slots"]]
    assert np.min(np.diff(t)) >= 10
    shifted = x.copy()
    offset = 3*x.shape[1]//4
    delta = np.log1p(-.03)*(np.arange(len(t))%2)
    shifted[:2, offset+t] += delta
    changed, second = schedule_for(shifted, lib, params, "discovery")
    np.testing.assert_array_equal(second["slots"], pred["slots"])
    assert events(changed, second, params) == events(data, pred, params, delta)
    np.testing.assert_array_equal(schedule(np.arange(25), np.zeros(25), 0), [0,10,20])
    assert np.isclose(depth(np.array([-2., 1., -3., 4., 9.])), 1.-np.exp(-8.))


if __name__ == "__main__":
    m, rows = sample()
    challenges(rows)
    replay(m, rows)
    print("320 TESS targets, 834 modeled visits, 5,004 aligned cases and 256 noisy schedules verified.")
