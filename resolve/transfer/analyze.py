"""Synchronized comparison-star medians and target A trials from saved shifts."""
from measure import HERE, IDS, META, TARGET, np, pd


def write(rows, stem):
    df = pd.DataFrame(rows)
    df.to_csv(HERE / (stem + ".csv"), index=False, float_format="%.10g")
    return df


def upper(q, x):
    ref = np.sort(q)
    return (len(ref)+1-np.searchsorted(ref, x, side="left"))/(len(ref)+1)


def eligible(key, ratio):
    return ((ratio >= .8) & (ratio <= 1.2)) if key == "matched" else (ratio >= .6)


def evaluate():
    data = pd.read_csv(HERE / "samples.csv.gz")
    assert len(data) == 23*4308

    def grid(field):
        return data.pivot(index=["side", "shift"], columns="epic", values=field)[IDS].to_numpy().reshape(2, 2154, -1)

    score = grid("score")
    E = grid("energy")
    ratio = E/E[:, :1]
    add = {label: grid(label) for label in ["full", "half", "reverse"]}
    add["zero"] = np.zeros_like(E)
    A = grid("star_A")[:, :, 0]
    flat = (META.flat[IDS].to_numpy() > .8) & (np.array(IDS) != TARGET)
    assert sum(flat) == 14
    groups = {"bright": np.arange(len(IDS)) > 0, "flat": flat}
    stars, controls, target = [], [], []
    for key in ["matched", "broad"]:
        gate = eligible(key, ratio)
        for k, interval in enumerate(["early", "late", "difference"]):
            compare = k == 2
            valid = gate.all(axis=0) if compare else gate[k]
            scores = score[0]-score[1] if compare else score[k]
            for j, i in enumerate(IDS):
                actual = scores[0, j]
                samples = scores[valid[:, j], j][1:]
                stars.append(dict(gate=key, interval=interval, epic=i, flat=META.flat[i] > .8,
                                  score=actual, shifts=len(samples), upper=upper(samples, actual)))
            # The target uses the actual A model in each interval.
            mask = valid[:, 0]
            actual = scores[0, 0]
            null = scores[mask, 0][1:]
            early, late = A[:, mask][:, 1:]
            injected = null+(early-late if compare else [early, late][k])
            q = np.quantile(null, .99)
            rec = dict(gate=key, interval=interval, actual=actual, shifts=len(null),
                       upper=upper(null, actual), q99=q, expected=A[0, 0]-A[1, 0] if compare else A[k, 0],
                       low_A=np.quantile(injected, .01), high_A=np.quantile(injected, .99),
                       lower_A=upper(-injected, -actual))
            if compare:
                limit = np.quantile(abs(injected), .99)
                rec.update(abs99_A=limit, upper_abs_A=upper(abs(injected), abs(actual)),
                           change_early=np.mean(abs(null+early) > limit),
                           change_late=np.mean(abs(null-late) > limit))
            else:
                rec.update(recovery=np.mean(injected > q))
            target.append(rec)
            for name, select in groups.items():
                usable = valid[:, select]
                n = usable.sum(axis=1)
                ok = n >= select.sum()/2
                ix = np.flatnonzero(ok)[1:]
                obs = scores[0, select]
                median = np.median(obs)
                leave = [np.median(np.delete(obs, j)) for j in range(len(obs))]
                values = np.where(usable[ix], scores[ix][:, select], np.nan)
                null = np.nanmedian(values, axis=1)
                positive = np.count_nonzero(obs > 0)
                shared = upper(null, median) <= .01 and positive > len(obs)/2
                rec = dict(gate=key, sample=name, interval=interval, stars=len(obs),
                           observed=median, positive=positive, min_omit=min(leave), max_omit=max(leave),
                           shifts=len(null), min_stars=n[ix].min(), median_stars=np.median(n[ix]),
                           upper=upper(null, median), shared=shared, q99=np.quantile(null, .99))
                # For a difference inject in the early half only.
                for label, amount in add.items():
                    y = values+amount[0 if compare else k, ix][:, select]
                    sim = np.nanmedian(y, axis=1)
                    flag = (upper(null, sim) <= .01) & ((y > 0).sum(axis=1) > n[ix]/2)
                    rec[label] = flag.mean()
                    if label == "full":
                        rec["full05"] = np.quantile(sim, .05)
                rec["sensitive"] = len(null) >= 200 and rec["full"] >= .8 and max(rec["zero"], rec["reverse"]) <= .05
                rec["below_full"] = rec["sensitive"] and median < rec["full05"]
                controls.append(rec)
    write(stars, "stars")
    print(write(target, "target").round(5).to_string(index=False))
    print(write(controls, "controls").round(4).to_string(index=False))


if __name__ == "__main__":
    evaluate()
