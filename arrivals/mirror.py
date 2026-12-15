"""Use the SNAD distribution of unflagged DR24 epochs when the IRSA cone search times out.

Positions and exposure identities come from the original IRSA per-exposure catalogs.
The mirror stores the DR24 heliocentric MJD in a column named "mjd".
"""
import argparse
import hashlib
import json

from astropy.coordinates import SkyCoord
from astropy.time import Time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from frames import STORE, download, frozen, objects, scene
from geometry import PALOMAR, ROOT, xyz
from ground import combine, individual, main, mjd, query


URL = "https://db.ztf.snad.space/api/v3/data/dr24/oid/full/json"


def compare():
    """Cross-check the alternate distribution against a cached native cone."""
    row = frozen().loc[144]
    native = query(row, 45)
    sample = [825215400008044, 596111200006319, 596111200006437, 596111200006376]
    path = STORE / "mirror_trial.json"
    download(path, URL, [("oid", i) for i in sample])
    data = json.loads(path.read_bytes())
    # The first ID is a distant test object. The three others are in this cone.
    for oid in sample[1:]:
        h = pd.DataFrame(data[str(oid)]["lc"])
        d = native[native.oid == oid]
        assert len(d) and len(h) == data[str(oid)]["meta"]["ngoodobs"]
        delta = abs(d.hjd.to_numpy()[:, None] - 2400000.5 - h.mjd.to_numpy()[None, :]) * 86400
        ok = delta.min(axis=1) < 1
        np.testing.assert_array_equal(ok, d.catflags.eq(0).to_numpy())
        j = delta.argmin(axis=1)[ok]
        assert len(np.unique(j)) == ok.sum()
        diff = abs(d.mag.to_numpy()[ok] - h.mag.to_numpy()[j])
        assert diff.max() < 2e-6
        print(oid, "matched, flagged and absent, worst |dm|:", ok.sum(), (~ok).sum(), diff.max())


def compare_counts():
    """Compare with the public subset. NGOODOBS also includes unreleased epochs."""
    ids = set(pd.read_csv(ROOT / "controls.csv").oid)
    for _, row in frozen().iterrows():
        match = candidates(row)
        ids.update(match.loc[match.sep <= 1.5, "oid"])
    sql = ("SELECT oid,ngoodobsrel FROM ztf_objects_dr24 WHERE oid IN ("
           + ",".join(map(str, sorted(ids))) + ")")
    path = STORE / "public_counts.csv"
    download(path, "https://irsa.ipac.caltech.edu/TAP/sync",
             dict(QUERY=sql, LANG="ADQL", FORMAT="csv", REQUEST="doQuery"))
    counts = pd.read_csv(path).set_index("oid").ngoodobsrel
    assert set(counts.index) == ids
    checked = set()
    for p in STORE.glob("dr24-*.json"):
        for oid, data in json.loads(p.read_bytes()).items():
            if int(oid) in ids:
                assert counts.loc[int(oid)] == len(data["lc"])
                checked.add(int(oid))
    assert checked == ids
    print("All publicly released counts agree:", len(checked))


def curves(oids):
    q = list(map(str, sorted(oids)))
    key = hashlib.sha256(",".join(q).encode()).hexdigest()[:20]
    path = STORE / f"dr24-{key}.json"
    download(path, URL, [("oid", i) for i in q])
    data = json.loads(path.read_bytes())
    if set(q) != set(data):
        raise ValueError(f"Incomplete mirror response for {key}")
    return data


def candidates(row):
    psf, reference = scene(row), objects(row)
    tree = cKDTree(xyz(reference.ra, reference.dec))
    # Match the individual detections back to their DR24 reference objects.
    # Use the same 1.5 arcsec radius as the ZTF matching pipeline.
    distance, index = tree.query(xyz(psf.ra, psf.dec), k=2)
    psf["nearest"] = distance[:, 0] * 206264.806
    psf["second"] = distance[:, 1] * 206264.806
    psf["oid"] = reference.index.to_numpy()[index[:, 0]]
    return psf[(psf.nearest <= 1.5) & (psf.sep <= 180)].drop_duplicates("oid")


def extract(item, detection, row, audit=None):
    if audit is None:
        audit = {}
    meta = item["meta"]
    expected = (row.field, (row.ccdid-1)*4 + row.qid-1, row.filtercode)
    assert (meta["fieldid"], meta["rcid"], meta["filter"]) == expected
    assert len(item["lc"]) == meta["ngoodobs"]
    if meta["ngoodobs"] < 21:
        audit.update(status="few good visits")
        return None
    when = Time(mjd(row), format="mjd", scale="utc", location=PALOMAR)
    coord = SkyCoord(detection.ra, detection.dec, unit="deg")
    expected_hmjd = mjd(row) + when.light_travel_time(coord, kind="heliocentric").to_value("day")
    raw = pd.DataFrame(item["lc"]).rename(columns={"mjd": "hmjd"})
    hits = np.where(np.abs(raw.hmjd - expected_hmjd) * 86400 < 1)[0]
    if len(hits) != 1:
        audit.update(status="no unique good epoch")
        return None
    event = raw.iloc[hits[0]].copy()
    if not (event.magerr > 0 and np.isfinite(event.magerr) and np.isfinite(event.mag)):
        audit.update(status="invalid measurement")
        return None
    event["oid"], event["sep"] = int(detection.oid), detection.sep
    # Only points close to the 1 and 365 day cuts need a time conversion.
    # The heliocentric correction never approaches 0.01 day.
    raw["mjd"] = raw.hmjd
    dt = np.abs(raw.hmjd - mjd(row))
    edge = (abs(dt-1) < .01) | (abs(dt-365) < .01)
    if edge.any():
        guess = Time(raw.hmjd[edge].to_numpy(), format="mjd", scale="utc", location=PALOMAR)
        raw.loc[edge, "mjd"] -= guess.light_travel_time(coord, kind="heliocentric").to_value("day")
    q = raw[np.isfinite(raw.mag) & np.isfinite(raw.magerr) & (raw.magerr > 0)]
    result = individual(q, event, mjd(row))
    if result is None:
        n = q.loc[(q.mjd - mjd(row)).abs().between(1, 365, inclusive="right"), "mjd"].nunique()
        audit.update(status="short baseline", n=n)
        return None
    result.update(dt_s=(event.hmjd-expected_hmjd)*86400, reference_arcsec=detection.nearest,
                  psf_delta_mag=detection.mag-event.mag, second_arcsec=detection.second)
    return result


def check(node):
    row = exposures.loc[node.name]
    match = candidates(row)
    targets = match[match.sep <= 1.5]
    if targets.empty:
        return {"status": "no reference match"}, []
    if (match.sep < 3).sum() != 1 or targets.iloc[0].second <= 1.5:
        return {"status": "ambiguous match"}, []
    target = next(targets.itertuples())
    audit = dict(oid=target.oid, separation=target.sep)
    primary = extract(curves([target.oid])[str(target.oid)], target, row, audit)
    if primary is None:
        return audit, []
    controls = []
    options = match[(match.sep >= 6) & (match.second > 1.5)]
    for start in range(0, len(options), 20):
        block = options.iloc[start:start+20]
        data = curves(block.oid)
        for r in block.itertuples():
            v = extract(data[str(r.oid)], r, row)
            if v is not None and max(v["quoted"], v["scatter"]) <= .03:
                controls.append(v)
            if len(controls) == 8:
                return combine(primary, controls)
    return combine(primary, controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true", help="Verify mirror against IRSA only")
    if parser.parse_args().compare:
        compare()
        compare_counts()
    else:
        exposures = frozen()
        main(check)
