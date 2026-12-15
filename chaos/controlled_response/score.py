"""Fixed trigger and relative timing decisions across hardware operating points."""
import sys
import numpy as np
import pandas as pd
from archive import CURRENT, LEVELS, SHIFTS, GATES, ROOT, pin

FROZEN = ["archive.py", "sources.md", "protocol.md", "A_manifest.json",
          "A_gates.npz", "score.py", "A_scores.csv"]
OUTPUTS = ["lock.json", "B_manifest.json", "B_gates.npz", "B_scores.csv", "transfer.csv"]


def table(name, rows, check=False):
    df = pd.DataFrame(rows)
    file = ROOT/(name+".csv")
    if not check and not file.exists():
        df.to_csv(file, index=False, lineterminator="\n", float_format="%.14g")
    pd.testing.assert_frame_equal(pd.read_csv(file), df, check_dtype=False, check_exact=False,
                                  rtol=1e-7, atol=1e-9)
    return df


def cutoff(x, threshold):
    return .5*((x[0] >= threshold).mean()+(x[1] < threshold).mean())


def timing(early, late):
    pulse = np.maximum(early, late) >= 30.
    strong = early-late > .2*(abs(early)+abs(late))
    hits = np.where(strong[0] & pulse[0], 1., 0.)
    weak = np.where(~strong[1] & pulse[1], 1., 0.)
    return .5*(hits.mean()+weak.mean()), pulse[:2].mean()


def recalibrated(arrays, current, shift):
    # One reference capture set for this current, one separate real-time series.
    features = []
    for fig in (7, 6):
        w = np.stack([arrays[f"f{fig}_{current:.1f}_{level}"] for level in LEVELS[:2]]).astype(float)
        w = w.mean(2) if fig == 7 else w[:, 0]
        u = w[:, :, 1, SHIFTS.index(shift)]
        a, b = u[:, :, GATES.index(200)], u[:, :, GATES.index(350)]
        relative = (a-b)/np.maximum(abs(a)+abs(b), 1.e-9)
        features.append((relative, np.maximum(a, b) >= 30.))
    train, ok = features[0]
    if not ok.any(1).all():
        return np.nan
    center = [np.median(t[v]) for t, v in zip(train, ok)]
    test, seen = features[1]
    predict = (test-np.mean(center))*(center[0]-center[1]) > 0
    return .5*((predict[0] & seen[0]).mean()+(~predict[1] & seen[1]).mean())


def score(arrays, fig, current, shift):
    data = np.stack([arrays[f"f{fig}_{current:.1f}_{level}"] for level in LEVELS]).astype(float)
    # RIS traces contain two periods of a reconstructed waveform. Count one trace.
    m = data[:, 0] if fig == 6 else data.mean(2)
    x, y = [dict(zip(GATES, np.moveaxis(m[:, :, p, SHIFTS.index(shift)], -1, 0))) for p in (0, 1)]
    trigger = (y[250][0] >= 35).mean()
    immediate = (y[0][0] >= 35).mean()
    weak_trigger = (y[250][2] >= 35).mean()
    blank = np.stack([y[-1500], y[1500]])
    false = (blank >= 35).mean()
    tail = abs(np.median(x[250][0]))/max(1.e-9, abs(np.median(x[0][0])))
    recognized = int(trigger >= .80 and max(immediate, weak_trigger, false) <= .05 and tail <= .25)
    coded, coverage = timing(y[200], y[350])
    linear, _ = timing(50*x[-50], 50*x[100])
    direct = cutoff(x[0], 1.2)
    early = cutoff(y[0], 4.)
    distinguish = int(coded >= .70 and min(coded-early, coded-linear) >= .10-1e-12)
    return dict(figure=fig, mA=current, shift_ps=shift, observations=len(y[0][0]),
                input_peak_mV=np.median(x[0][0]), input_late_mV=np.median(x[250][0]),
                output_now_mV=np.median(y[0][0]), output_late_mV=np.median(y[250][0]),
                input_tail=tail, trigger=trigger, immediate=immediate, weak_trigger=weak_trigger,
                empty_false=false, recognized=recognized, code_accuracy=coded, coverage=coverage,
                direct_input=direct, immediate_output=early, linear_copy=linear, distinguish=distinguish,
                recalibrated=recalibrated(arrays, current, shift) if fig == 6 else np.nan,
                beats_input=int(distinguish and coded-direct >= .05-1e-12))


def analyze(stage, check=False):
    if stage == "B":
        pin("lock.json", FROZEN)
    with np.load(ROOT/f"{stage}_gates.npz") as arrays:
        rows = [score(arrays, f, c, dt) for f in (6, 7) for c in CURRENT[stage] for dt in SHIFTS]
    return table(stage+"_scores", rows, check)


def transfer(df, check=False):
    rows = []
    for (f, dt), g in df.groupby(["figure", "shift_ps"]):
        rows.append(dict(figure=f, shift_ps=dt, currents=len(g), trigger_rates=g.trigger.mean(),
                         empty_false=g.empty_false.mean(), weak_rates=g.weak_trigger.mean(),
                         recognized=g.recognized.sum(), coded=g.code_accuracy.mean(),
                         worst_coded=g.code_accuracy.min(), direct=g.direct_input.mean(),
                         immediate=g.immediate_output.mean(), linear=g.linear_copy.mean(),
                         distinguish=g.distinguish.sum(), beats_input=g.beats_input.sum(),
                         calibrated=g.recalibrated.mean(), defined=g.recalibrated.count()))
    return table("transfer", rows, check)


if __name__ == "__main__":
    stage = sys.argv[1]
    result = analyze(stage)
    if stage == "A":
        pin("lock.json", FROZEN, True)
    elif stage == "B":
        transfer(result)
        pin("receipt.json", OUTPUTS, True)
    print(result[result.shift_ps == 0].round(3).to_string(index=False))


