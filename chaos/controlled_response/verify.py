"""Check both local locks and reproduce all scores without network access."""
import argparse
from unittest.mock import patch
import archive
import json
import numpy as np
from archive import CURRENT, LEVELS, ROOT, SHIFTS, build, pin
import audit
import score
import wavelength


def independent(stage, result):
    # For any response with max(E,L) >= 30 the fractional test is E > 1.5 L.
    mf = json.loads((ROOT/f"{stage}_manifest.json").read_text())["members"]
    assert len({r["sha256"] for r in mf}) == len(mf) == 24*len(CURRENT[stage])
    with np.load(ROOT/f"{stage}_gates.npz") as arrays:
        for row in result.itertuples():
            values = []
            for level in LEVELS:
                a = arrays[f"f{row.figure}_{row.mA:.1f}_{level}"].astype(float)
                assert a.shape == ((1, 100, 2, 5, 8) if row.figure == 6 else (3, 2, 2, 5, 8))
                v = a[:, :, 1, SHIFTS.index(row.shift_ps)]
                values.append(v.reshape(100, 8) if row.figure == 6 else (v[:, 0]+v[:, 1])/2)
            high, low, weak = values
            decisions = []
            for label, x in enumerate((high, low)):
                valid = np.maximum(x[:, 4], x[:, 6]) >= 30.
                chose_high = x[:, 4] > 1.5*x[:, 6]
                decisions.extend(valid & (chose_high == (label == 0)))
            np.testing.assert_allclose(np.mean(decisions), row.code_accuracy)
            np.testing.assert_allclose((high[:, 5] >= 35).mean(), row.trigger)
            np.testing.assert_allclose((weak[:, 5] >= 35).mean(), row.weak_trigger)
            np.testing.assert_allclose((np.concatenate(values)[:, [0, 7]] >= 35).mean(), row.empty_false)


def checks(full=False):
    if not __debug__:
        raise RuntimeError("Run without -O")
    for lock, names in [("lock.json", score.FROZEN), ("receipt.json", score.OUTPUTS),
                        ("light_lock.json", wavelength.FROZEN), ("light_receipt.json", wavelength.FINAL)]:
        pin(lock, names)
    refs = json.loads((ROOT/"source_audit.json").read_text())
    assert refs["12"]["layout"] == [["idi_out", [1, 10997], "double"]]
    assert refs["12"]["mat"] == 3150 and refs["13"]["mat"] == 1550
    assert min(map(int, refs["12"]["gains"])) == 30
    for stage in "AB":
        result = score.analyze(stage, check=True)
        independent(stage, result)
        controls = wavelength.scores(stage, check=True)
        with np.load(ROOT/f"{stage}_light.npz") as data:
            for row in controls.itertuples():
                for run in (0, 9, 15):
                    x = data[f"{row.mA:.1f}_{run}"]
                    assert x.shape == (3, 200) and np.isfinite(x).all()
                    assert int((x[1] >= 35).sum()) == getattr(row, f"fires_{run}")
        if stage == "B":
            score.transfer(result, check=True)
            fixed = result[(result.figure == 6) & (result.shift_ps == 0)]
            assert round(100*fixed.trigger.sum()) == 366
            assert round(200*fixed.code_accuracy.sum()) == 569
            assert round(200*fixed.direct_input.sum()) == 706
            assert fixed.empty_false.sum() == fixed.weak_trigger.sum() == 0
            assert controls.fires_9.sum() == 1000 and controls.fires_15.sum() == 647
        if full:
            # The two supplementary scripts register extra archives in the shared URL map.
            primary = {k: archive.FILES[k] for k in (6, 7)}
            with patch.dict(archive.FILES, primary, clear=True):
                build(stage, check=True)
            wavelength.acquire(stage, check=True)
    if full:
        audit.inspect()
    print("Verified 144 primary waveform members by gate summaries and 6 wavelength sweeps.")
    print("Real-time held-out level decisions: 569/1000 at output and 706/1000 at input.")


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--cache", action="store_true", help="re-extract all cached archive measurements")
    checks(args.parse_args().cache)


