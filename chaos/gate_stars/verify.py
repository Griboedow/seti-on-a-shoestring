"""Verify the frozen sample, integer credit audit and two end-to-end stellar replays."""
import argparse
from survey import (HERE, FLUXES, METHODS, PARTS, SIZES, audit, chosen, gate, manifests,
                    np, packet, pd, pin, score, shuffle, summary)


def report(df, checks):
    results = summary(df)
    print(results.groupby("group")[["local", "gaussian", "margin"]].agg(["size", "median", "max"]))
    clean = df[["A_clean", "B_clean", "C_clean"]].all(axis=1)
    print("All visits above crowding threshold", int(clean.sum()))
    print("Coverage losses among clean visits", int((clean & ~df.covered.astype(bool)).sum()))
    usable = df[df.covered == 1]
    frames = usable[["B_frames", "C_frames"]].to_numpy().ravel()
    centers = usable[["B_centers", "C_centers"]].to_numpy().ravel()
    expected = np.prod((frames[:, None]-np.arange(5))/(4096-np.arange(5)), axis=1)
    print("Frames, centers, random-mask expected center fraction",
          frames.sum(), centers.sum(), frames.mean()/4096, centers.mean()/4092, expected.mean())
    print("Stars at or above 75% by method", (results[["local", "gaussian"]] >= .75).sum().to_dict())
    print("Repeatable ten-point advantage", int((results.margin >= .10).sum()))
    _, targets = chosen(df)
    focus = pd.concat([df[df.TICID.isin(targets)], checks])
    for r in focus[focus.covered == 1].to_dict("records"):
        print(r["TICID"], r["test"], r["group"], r["B_centers"], r["C_centers"])
        for reduction in FLUXES:
            print(reduction, {method: [round(score(r, reduction, method, part), 5)
                                       for part in ("B", "C")] for method in METHODS})


def check_record(rec):
    rows = manifests()[rec.TICID]
    assert rec.group == rows["A"]["group"]
    for stage, visit in rows.items():
        assert rec[stage+"_sector"] == visit["sector"]
        assert rec[stage+"_clean"] == int(visit["status"] == "ok" and visit["crowd"] >= 0.8)
    assert 0 <= rec.starts <= 4087*rec.A_clean
    for stage, name, size in zip("ABC", PARTS, SIZES[1:], strict=True):
        frames, centers = rec[name+"_frames"], rec[name+"_centers"]
        assert 0 <= frames <= (size//2)*rec[stage+"_clean"]
        assert max(0, size//2-4-5*(size//2-frames)) <= centers <= max(0, frames-4)
    covered = rec.starts >= 256 and min(rec[s+"_centers"] for s in PARTS) >= 200
    assert bool(rec.covered) == covered
    for method, params in METHODS.items():
        for reduction in FLUXES:
            prefix = reduction + "_" + method
            for name in PARTS:
                credits = np.array([rec[f"{prefix}{i}_{name}"] for i in range(len(params))])
                if not covered:
                    assert np.isnan(credits).all()
                    continue
                assert (credits == np.rint(credits)).all()
                assert (credits >= 0).all() and (credits <= 2*rec[name+"_centers"]).all()
                if method in ("local", "zero"):
                    assert not (credits % 2).any()
                if method != "zero" and name == "cal":
                    assert int(rec[prefix+"_choice"]) == int(credits.argmax())
                if method == "zero":
                    assert rec[f"pdc_zero0_{name}"] == rec[f"sap_zero0_{name}"]


def compare(rec, actual):
    for key in rec.index:
        if pd.isna(rec[key]):
            assert key not in actual
        else:
            assert rec[key] == actual[key], (rec.TICID, key, rec[key], actual[key])


def tests(cache):
    pin()
    df = pd.read_csv(HERE/"decisions.csv")
    checks = pd.read_csv(HERE/"checks.csv")
    assert list(df.TICID) == sorted(manifests()) and df.test.eq("primary").all()
    assert df.group.value_counts().to_dict() == {"active": 138, "hosts": 182}
    for _, row in pd.concat([df, checks]).iterrows():
        check_record(row)
    best, targets = chosen(df)
    assert set(best) == set(targets) == {270577175, 149175965}
    complete = df[df.covered == 1]
    assert complete.group.value_counts().to_dict() == {"active": 115, "hosts": 169}
    assert complete[["B_centers", "C_centers"]].to_numpy().sum() == 2048125
    result = summary(df)
    assert result.local.max() < .75 and result.margin.max() < .10
    assert (result.margin > 0).sum() == 23
    assert result[result.gaussian >= .75].TICID.tolist() == [270577175]
    assert summary(checks)[["local", "gaussian"]].to_numpy().max() < .75
    assert list(zip(checks.TICID, checks.test)) == [
        (tic, mode) for tic in targets for mode in ("later", "shuffled")]
    for tic in targets:
        original = df[df.TICID == tic].iloc[0]
        repeat = checks[(checks.TICID == tic) & (checks.test == "later")].iloc[0]
        permuted = checks[(checks.TICID == tic) & (checks.test == "shuffled")].iloc[0]
        for key in ["starts", *(s+t for s in PARTS for t in ("_frames", "_centers"))]:
            assert original[key] == permuted[key]
        if repeat.covered:
            for key in df.columns:
                if key.endswith(("_cal", "_choice")):
                    assert original[key] == repeat[key]
    for tic in best:
        if cache:
            packet(tic, False)
        with np.load(HERE/f"tic_{tic}.npz", allow_pickle=False) as file:
            values = file["flux"].astype(float)
        sections = np.split(values, np.cumsum(SIZES)[:-1], axis=1)
        compare(df[df.TICID == tic].iloc[0], audit(tic, sections))
        permuted = checks[(checks.TICID == tic) & (checks.test == "shuffled")].iloc[0]
        compare(permuted, audit(tic, shuffle(sections, tic), "shuffled"))
        print("Replayed full and shuffled records for TIC", tic)
    # When no contrast exists, all message choices are observationally identical.
    example = np.linspace(1., 2., 320)
    bits = np.arange(160) % 2
    assert np.array_equal(gate.gate(example, bits, 0), gate.gate(example, 1-bits, 0))
    report(df, checks)
    print("Verified", len(df), "primary targets and", len(checks), "follow-up rows.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", action="store_true", help="Compare examples against the source caches")
    tests(parser.parse_args().cache)
