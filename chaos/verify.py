"""Reconcile the reports with their tables and run all offline study checks."""
import math
import re
import subprocess
import sys
from collections import Counter

from archive import HERE, read


def verify_radio():
    all_files, stars = set(), set()
    tried = eligible = recovered = evaluated = 0
    for folder in (HERE, HERE / "extension"):
        manifest = read(folder / "manifest.csv")
        files = read(folder / "archive.csv")
        assert len(files) == len(manifest) == 84
        for item, record in zip(files, manifest, strict=True):
            assert (item["key"], item["md5"]) == (record["key"], record["md5"])
            assert item["url"] not in all_files
            all_files.add(item["url"])
        for r in read(folder / "validation.csv"):
            if r["mode"] == "quantized":
                assert r["star"] not in stars
                stars.add(r["star"])
                assert r["outcome"] != "pass"
                evaluated += r["outcome"] == "failed"
        for r in read(folder / "injections.csv"):
            if r["model"] == "tent" and float(r["rms"]) == 1:
                tried += 1
                eligible += int(r["eligible"])
                recovered += int(r["recovered"])
    assert (len(stars), evaluated, tried, eligible, recovered) == (20, 8, 640, 256, 237)
    print(f"{len(all_files)} scans, {evaluated}/{len(stars)} fields testable, "
          f"{recovered}/{eligible} eligible recoveries in {tried} placements.")
    rows = read(HERE / "shape_trials.csv")
    for model, rms, offset, pair, both in [
        ("tent", 1, 0, 59, 59), ("copied_noise", 1, 0, 59, 0),
        ("tent", 1, .5, 47, 0), ("tent", .5, 0, 36, 0),
    ]:
        group = [r for r in rows if r["model"] == model and float(r["rms"]) == rms
                 and float(r["offset"]) == offset]
        assert len(group) == 64
        assert sum(int(r["pair"]) for r in group) == pair
        assert sum(int(r["both"]) for r in group) == both
        for r in group:
            expected = int(r["pair"]) and float(r["min_target"]) >= .1 and float(r["max_control"]) < .1
            assert int(r["both"]) == expected


def verify_followup():
    headers = read(HERE / "gj180_manifest.csv")
    inputs = {r["key"]: r for r in read(HERE / "extension/archive.csv")}
    assert len(headers) == len({r["sha256"] for r in headers}) == 24
    pred = next(r for r in read(HERE / "extension/forecasts.csv") if r["star"] == "HIP22762")
    assert (int(pred["tile"]), int(pred["lag"])) == (11, 32)
    for i, r in enumerate(headers):
        key, group = r["key"].rsplit("_", 1)
        assert r["md5"] == inputs[key]["md5"]
        assert key == f"HIP22762_{i//4}" and int(group) == i % 4
        windows = list(map(int, r["windows"].split()))
        assert windows == [20 + 24*(4*int(group)+j) for j in range(4)]
        assert not {64, 160, 256, 352}.intersection(windows)
    rows = read(HERE / "gj180.csv")
    for a, higher, counts in [(0, 9, [1, 1, 0]), (.5, 11, [3, 4, 4]), (1, 12, [4, 4, 4])]:
        r = [v for v in rows if float(v["injected_rms"]) == a]
        assert len(r) == len({(v["scan"], v["group"]) for v in r}) == 12
        assert all(math.isfinite(float(v["target"]) + float(v["control"])) for v in r)
        assert sum(float(v["target"]) > float(v["control"]) for v in r) == higher
        for scan, n in zip((0, 2, 4), counts):
            assert sum(float(v["target"]) > max(0, float(v["control"]))
                       for v in r if int(v["scan"]) == scan) == n


def verify_shared_data():
    """Reconcile the observing time and shared-clock ranks across all reports."""
    from collect import WINDOWS

    scans = {}
    seen = set()
    seconds = [0., 0.]

    def account(row, windows):
        digest = row["md5"]
        direction, dt = scans[digest]
        assert dt == float(row["dt"])
        for w in windows:
            assert (digest, w) not in seen
            seen.add((digest, w))
            seconds[direction] += 2048*dt

    for folder in (HERE, HERE / "extension"):
        for i, row in enumerate(read(folder / "manifest.csv")):
            assert row["md5"] not in scans
            scans[row["md5"]] = i % 2, float(row["dt"])
            account(row, WINDOWS)
    for path, key in [("gj180_manifest.csv", "windows"), ("blind_radio/new_manifest.csv", "blocks"),
                      ("joint_radio/manifest.csv", "blocks"), ("grammar_radio/manifest.csv", "blocks"),
                      ("grammar_radio/recheck_manifest.csv", "blocks"),
                      ("return_radio/manifest.csv", "blocks")]:
        for row in read(HERE / path):
            account(row, map(int, row[key].split()))
    assert len(scans) == 168 and len(seen) == 2376
    assert [round(t, 2) for t in seconds] == [850.40, 850.40]
    print(f"{len(seen)} disjoint time blocks, {seconds[0]:.2f} s per direction class.")
    shared = read(HERE / "blind_radio/shared_clock.csv")
    assert len({(r["star"], r["scan"], r["tile"]) for r in shared}) == 96
    groups = [(str(i), d) for i in (1, 2) for d in ("target", "comparison")]
    assert Counter((r["tile"], r["direction"]) for r in shared) == dict.fromkeys(groups, 24)
    tops = Counter((r["tile"], r["direction"]) for r in shared if r["top_percent"] == "1")
    assert [tops[g] for g in groups] == [6, 16, 7, 13]


def verify_pulsar_samples():
    ranges = []
    for folder, blocks in (("pulsar_field", ("pilot", "check", *"ABCDEF")),
                           ("pulsar_map", "GHI")):
        for block in blocks:
            for row in read(HERE / folder / (block + "_ranges.csv")):
                ranges.append((int(row["first"]), int(row["last"])))
    ranges.sort()
    assert len(ranges) == 656
    assert all(0 <= lo < hi < 12_000_000_000 for lo, hi in ranges)
    assert all(a[1] < b[0] for a, b in zip(ranges, ranges[1:]))
    assert sum(hi - lo + 1 for lo, hi in ranges) == 3_170_446_732
    print("B1642-03: 656 disjoint ranges across timing, coherence and phase-map tests.")


def main():
    if not __debug__:
        raise RuntimeError("Run checks without Python optimization")
    suites = [(".", ["-m", "unittest", "test_pairs"]), ("optical", ["-m", "unittest", "test_fold"]),
              ("geometry", ["limits.py"]), ("optical_blind", ["-m", "unittest", "test_blind"]),
              ("blind_radio", ["test_bank.py"])]
    suites.extend((d, ["verify.py"]) for d in
                  ("extension", "blind_radio", "intervals", "half_sample", "moments", "moment_match",
                   "skewness", "joint_radio", "joint_visits", "joint_optical",
                   "grammar_radio", "grammar_visits", "grammar_optical", "grammar_transits",
                   "return_visits", "return_epochs", "return_optical", "return_radio",
                   "return_phase", "phase_window", "pulsar_order", "pulsar_field", "pulsar_map",
                   "masers", "repeat_frb", "accretion", "signed_echo", "maser_targets",
                   "drifting_echo", "burst_timing", "stellar_timing", "echo_edges",
                   "reference_prediction", "state_slots", "paired_slots", "stimulated_oh",
                   "polarization_clock", "line_polarization", "xray_pulses", "scintillation",
                   "clock_phase", "polarization_angle", "parallel_reference", "laser_control",
                   "reference_age", "differential_tail", "pilot_budget", "path_geometry",
                   "band_diversity", "phase_magnitude", "phase_repeats", "controlled_response",
                   "source_phase", "word_channel", "isolated_peaks", "word_bank",
                   "maser_phase_control", "spin_harmonics", "two_sites", "paired_pulses",
                   "permutation", "pump_memory", "parkes_count", "sample_gate", "gate_stars",
                   "mv_gate", "word_clock", "uv_gate", "qcl_light", "qcl_bits",
                   "repeat_link", "repeat_sky", "hand_reference", "phase_rounding",
                   "resolved_gate", "arrival_gate", "longitude_clock", "oh_sixty",
                   "spatial_phase", "spatial_control", "site_geometry",
                   "sector_reference", "sector_pulsar", "sector_sky", "bright_grid",
                   "duplex", "duplex_balance", "circuit_memory", "sky_memory",
                   "slope_pulsar", "kick_reference", "kick_sky", "missing_phase",
                   "phase_winding", "pump_kick", "pump_window", "spacecraft_gap",
                   "gap_clock", "gap_bridge", "maser_gap", "maser_bridge",
                   "pump_bound", "pump_budget", "chime_grid", "continuum_bridge",
                   "gated_pump", "readout_tuning", "sector_bound", "swing_track",
                   "sector_track", "sector_table", "pump_reference", "harmonic_pump",
                   "optical_pump", "beam_reference", "plateau_link", "plateau_bound",
                   "plateau_radio", "plateau_curve", "pulsar_swing", "pulsar_dilution"))
    suites.append(("gate_stars", ["pulsations.py"]))
    suites.append(("qcl_bits", ["check_fusion.py"]))
    for folder, args in suites:
        subprocess.run([sys.executable, *args], cwd=HERE / folder, check=True)
    verify_radio()
    verify_followup()
    verify_shared_data()
    verify_pulsar_samples()
    for folder in {HERE / name for name, _ in suites}:
        for doc in folder.glob("*.md"):
            for dest in re.findall(r"\]\(([^)]+)\)", doc.read_text(encoding="utf-8")):
                if not dest.startswith(("https://", "http://", "#")):
                    assert (doc.parent / dest.split("#")[0]).exists(), (doc, dest)
    print("Combined counts, separate GJ 180 windows and local document links verified.")


if __name__ == "__main__":
    main()
