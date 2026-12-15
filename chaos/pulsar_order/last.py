"""Keep the failed 1.4 GHz gain cut. Process a rescaled copy for diagnosis only."""
import order
from order import HERE, SCR, np, pd, checksum, evaluate, reduce_file
from tempfile import TemporaryDirectory
from fetch import hashlib


def inspect_gain(row):
    path = SCR/(row.source+"C.fil")
    x = np.memmap(path, dtype="<u2", offset=359, mode="r").reshape(-1, 256)
    med = np.median(x[::20], axis=0)
    # No low-half channel can meet the original med < 500 requirement.
    assert row.first_mhz == 1441.4 and np.min(med[128:]) >= 500
    print("Minimum low-band median in digital units", np.min(med[128:]))
    with TemporaryDirectory(dir=SCR) as folder:
        tmp = order.SCR = HERE/folder
        try:
            with path.open("rb") as src, (tmp/path.name).open("wb") as out:
                out.write(src.read(359))
                for i in range(0, len(x), 4096):
                    a = x[i:i+4096].astype(np.uint32)
                    counter = a[:, 0].copy()
                    a = (a+32)//64
                    a[:, 0] = counter
                    out.write(a.astype("<u2").tobytes())
            return reduce_file(row)
        finally:
            order.SCR = SCR


def run():
    checksum()
    rows = pd.read_csv(HERE/"C_files.csv")
    data = []
    for r in rows.itertuples():
        with (SCR/(r.source+"C.fil")).open("rb") as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == r.sha256
        data.append(reduce_file(r) if r.source == "B0329+54" else inspect_gain(r))
    pulses, folds, shapes = zip(*data)
    def save(table, name):
        out = HERE/("C_"+name+".csv")
        table.to_csv(out, index=False, lineterminator="\n", float_format="%.12g")
        return pd.read_csv(out)
    df = save(pd.concat(pulses), "pulses")
    stats = pd.DataFrame(folds)
    stats["diagnostic_only"] = stats.source == "B2111+46"
    stats = save(stats, "folds")
    save(pd.concat(shapes), "profiles")
    frozen = pd.read_csv(HERE/"rules.csv", index_col=[0, 1, 2])
    scores = evaluate(df, stats, frozen)
    scores["diagnostic_only"] = scores.source == "B2111+46"
    scores.loc[scores.diagnostic_only, "passed"] = False
    print(save(scores, "scores").round(3).to_string(index=False))


if __name__ == "__main__":
    run()
