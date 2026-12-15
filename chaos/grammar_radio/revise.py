"""A single follow-up calibration of the revised persistence and repetition vetoes."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from acquire import HERE, inputs
from grammar import alphabet, bins, later, discover, decide, diagnostics, mle
from search import cached, locked
from simulate import CASES, generate

NEW_CASES = CASES+[("random_rule", 2.)]


def extra(x, fit, control):
    x = x[np.isfinite(x).all(axis=1)]
    z = bins(x, fit["width"])
    k = fit["alphabet"]
    s = alphabet(z, k)
    transitions = np.bincount((k*s[:, :-1]+s[:, 1:]).ravel(), minlength=k*k)
    entropy = -mle(transitions[None], k)[0]/(transitions.sum()*np.log2(k))
    z = z-z.mean(axis=1, keepdims=True)
    spec = np.fft.rfft(z, n=2*z.shape[1])
    ac = np.fft.irfft(np.sum(abs(spec)**2, axis=0))
    peak = np.max(abs(ac[2:49]))/ac[0]
    return dict(entropy=float(entropy), peak=float(peak), control=float(control),
                keep=int(entropy >= .9 and peak < .35 and control < .01))


def compare(x, g, t, name, rms, sky=False):
    if sky:
        fit = json.loads((HERE/"models.json").read_text())[32*g+t]
        row = inputs.read(HERE/"validation.csv")[32*g+t]
        base = int(row["retained"])
        y = x
        visits = [later(x[i:i+2], fit) for i in (2, 4)]
        ok = int(row["usable"])
    else:
        w = int(np.random.default_rng([94372, g, t]).choice([4, 6, 8]))
        y = x.copy()
        for i in range(6):
            if i%2 and name != "shared":
                continue
            for m in range(4):
                seed = [89613, g, t, i, m, int(name == "random_rule")]
                y[i,m] += rms*generate(name, w, seed)
        fit, a = discover(y[:2])
        visits = [later(y[i:i+2], fit) for i in (2, 4)]
        status = decide([a, *visits])
        ok = status["usable"]
        base = status["preliminary"]
        if base:
            for i, tag in enumerate(("b", "c")):
                stats = diagnostics(y[2*i+2], fit, [12213, g, t, i])
                base *= int(not stats["pairs_ge"] and not stats["spectrum_ge"])
    out = dict(group=g, tile=t, model=name, rms=rms, usable=ok, primary=base)
    keep = base
    for i, tag in enumerate(("b", "c")):
        d = extra(y[2*i+2], fit, visits[i]["control"]) if base else {}
        for key in ("entropy", "peak", "control", "keep"):
            out[tag+"_"+key] = d.get(key, "")
        if base:
            keep *= d["keep"]
    return dict(**out, revised=keep)


def group(task):
    g, seq, hashes = task
    x = cached(seq, hashes)
    return [compare(x[:, t], g, t, name, rms)
            for t in [(5*g+j)%32 for j in (1, 9, 17, 25)] for name, rms in NEW_CASES]


def totals(data):
    for name, rms in NEW_CASES:
        rows = [r for r in data if r["model"] == name and float(r["rms"]) == rms]
        yield dict(model=name, rms=rms, attempted=len(rows), **{
            k:sum(int(r[k]) for r in rows) for k in ("usable", "primary", "revised")})


def hashes():
    return {f:inputs.digest(HERE/f) for f in ("revision_plan.md","revise.py","lock.json",
                                               "validation.csv","trials.csv","recovery.csv")}


if __name__ == "__main__":
    locked()
    path = HERE/"revision_lock.json"
    if not path.exists():
        path.write_text(json.dumps(hashes(), indent=2)+"\n")
    else:
        assert json.loads(path.read_text()) == hashes()
    log = {r["key"]: r["digest"] for f in ("training.csv", "later.csv") for r in inputs.read(HERE/f)}
    seq = inputs.schedule()
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(group, [(g, seq[6*g:6*g+6], log) for g in range(28)]))
    rows = [r for result in out for r in result]
    inputs.save(HERE/"revised_trials.csv", rows)
    inputs.save(HERE/"revised_counts.csv", list(totals(rows)))
    sky = compare(cached(seq[150:156], log)[:, 1], 25, 1, "observed", 0, True)
    inputs.save(HERE/"retrospective.csv", [sky])
    print(sky)
    for r in totals(rows):
        print(r)
