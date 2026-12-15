"""Offline replay of the search and simulations. --cache also refits FITS photometry."""
import hashlib
import json
import re
import sys
import numpy as np
import pandas as pd
import sources
import cycles
import validation
import diagnostics
import injections
import waveform
from sources import HERE, SCR, STARS, PLAN, pin
from fetch import FROZEN, read
from grid import train, SPACINGS, ALIASES


def offline(*args, **kwargs):
    raise AssertionError("Offline check requires local inputs")


def compare(name, frame, atol=1e-8):
    expected = pd.read_csv(HERE/(name+".csv"))
    pd.testing.assert_frame_equal(expected, frame, check_dtype=False, check_exact=False,
                                  rtol=2e-7, atol=atol)


def manifests(cache):
    sample = pd.read_csv(HERE/"sample.csv")
    files = pd.read_csv(HERE/"selection.csv")
    assert len(sample) == sample.kic.nunique() == 36
    assert (sample.retained == (sample.months >= 9)).all()
    assert set(sample[sample.retained].kic) == set(files.kic) == set(STARS)
    assert files["product"].nunique() == len(files) == 47
    assert files.bytes.sum() == 195503040
    assert len(SPACINGS) == 533 and np.min(abs(SPACINGS[:, None]/ALIASES-1)) > .006
    all_files, all_cycles = [], []
    for kic, rows in files.groupby("kic"):
        name, period = STARS[kic]
        assert (rows.name == name).all() and (rows.period == period).all()
        assert rows["product"].is_monotonic_increasing
        assert len(rows) == sample.set_index("kic").at[kic, "months"]
        for stage, ix in zip("ABC", np.array_split(rows.stage.to_numpy(), 3), strict=True):
            assert (ix == stage).all()
        for row in rows.itertuples():
            ident = str(kic).zfill(9)
            assert re.fullmatch("kplr"+ident+r"-\d{13}_slc\.fits", row.product)
            assert row.url == sources.BASE+"kepler/public/lightcurves/"+ident[:4]+"/"+ident+"/"+row.product
    for stage in "ABC":
        selected = files[files.stage == stage]
        meta = pd.read_csv(HERE/(stage+"_files.csv"))
        df = pd.read_csv(HERE/(stage+"_cycles.csv"))
        assert meta["product"].tolist() == selected["product"].tolist()
        assert (meta.kic.to_numpy() == selected.kic.to_numpy()).all()
        assert (meta.release == 25).all() and meta.sha256.str.fullmatch("[0-9a-f]{64}").all()
        assert meta.cadence.between(58.8, 58.9).all() and (meta.kept <= meta.n).all()
        assert not df.duplicated(["kic", "cycle"]).any()
        assert set(df["product"]) <= set(meta["product"])
        for identity, rows in df.groupby("product"):
            assert rows.n.sum() <= meta.set_index("product").at[identity, "kept"]
            assert rows.cycle.is_monotonic_increasing
        all_files.append(meta)
        all_cycles.append(df)
        if cache:
            compare(stage+"_files", pd.DataFrame([read(r)[0] for r in selected.itertuples()]))
            signals, template = cycles.reduce(stage)
            compare(stage+"_cycles", signals, atol=2e-4)
            if stage == "A":
                compare("A_template", template)
    observations = pd.concat(all_files)
    assert observations.sha256.nunique() == 47
    for _, obs in observations.groupby("kic"):
        assert (obs.start.to_numpy()[1:] > obs.end.to_numpy()[:-1]).all()
    assert (observations.n.sum(), observations.kept.sum()) == (1940850, 1792261)
    times = pd.concat(all_cycles)
    assert not times.duplicated(["kic", "cycle"]).any()
    assert (len(times), times.n.sum()) == (2151, 1629968)
    if cache:
        for record in pd.read_csv(HERE/"sources.csv").itertuples():
            assert hashlib.sha256((SCR/record.name).read_bytes()).hexdigest() == record.sha256
        for key, frame in sources.build().items():
            compare(key, frame)


def check(cache):
    sources.get = offline
    pin("design.json", PLAN)
    pin("lock.json", FROZEN)
    outputs = json.loads((HERE/"outputs.json").read_text())
    for name, digest in outputs.items():
        data = (HERE/name).read_bytes()
        if not name.endswith(".npz"):
            data = data.replace(b"\r\n", b"\n")
        assert hashlib.sha256(data).hexdigest() == digest, name
    manifests(cache)
    compare("forecast", train())
    checkup = validation.evaluate()
    for name, frame in checkup.items():
        compare(name, frame)
    assert not checkup["results"].accepted.any()
    n = train().n.sum()+checkup["visits"].n.sum()
    assert n == 1761
    compare("sensitivity", injections.trials())
    for name, frame in diagnostics.diagnostics().items():
        compare(name, frame)
    compare("waveform", waveform.check(raw=cache))
    print("Verified 47 products, 2151 pulses, 1761 intervals, three frozen forecasts,")
    print("999 surrogate families, timing injections, readout aliases and flux-shift replay.")
    if cache:
        print("Metadata, FITS digests, original and perturbed photometry refitted offline.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--cache"]):
        raise SystemExit("Use verify.py [--cache] without optimization")
    check(bool(sys.argv[1:]))
