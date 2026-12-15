"""Fit and lock A. Only 'test' reads B. See protocol.md for the decision rule."""
import json
import sys
import numpy as np
from voltage import HERE, LINES, load, sha, write, read
from bands import build
from rules import settings, best, coherence, null_draws, DRAWS

FILES = ("protocol.md","voltage.py","bands.py","rules.py","search.py",
         "A_ranges.csv","A_lines.csv","A_grid.csv","A_coherence.csv","forecast.json")


def hashes():
    return {f:sha((HERE/f).read_bytes().replace(b"\r\n",b"\n")) for f in FILES}


def locked():
    if hashes() != json.loads((HERE/"lock.json").read_text()):
        raise RuntimeError("Frozen inputs changed")
    return json.loads((HERE/"forecast.json").read_text())


def train():
    load("A")
    lines, data = build("A")
    grid, coh, bank = [], [], {}
    for info in lines:
        line = info["line"]
        rows = settings(data[line])
        grid.extend(dict(line=line,**r) for r in rows)
        coh.extend(coherence("A",line,data[line]))
        model = best(rows)
        bank[line] = dict(offset=info["offset"],ratio=info["ratio"],**model)
        print(line,model)
    if (HERE/"lock.json").exists():
        previous = locked()
        for line in LINES:
            for k,v in bank[line].items():
                np.testing.assert_allclose(previous[line][k],v,rtol=1.e-6,atol=.01 if k=="offset" else 1.e-6)
        return
    write("A_lines.csv",lines)
    write("A_grid.csv",grid)
    write("A_coherence.csv",coh)
    (HERE/"forecast.json").write_bytes((json.dumps(bank,indent=2)+"\n").encode())
    (HERE/"lock.json").write_bytes((json.dumps(hashes(),indent=2)+"\n").encode())


def evaluate(lines,data,bank):
    draws = np.column_stack([null_draws(data[line],bank[line],[58110,int(line)]) for line in LINES])
    maximum = draws.max(axis=1)
    refs = [dict(draw=i,**dict(zip(LINES,row,strict=True)),maximum=maximum[i]) for i,row in enumerate(draws)]
    coh,tests = [], []
    for info in lines:
        line = info["line"]
        f = bank[line]
        z = data[line]
        coh.extend(coherence("B",line,z))
        result, = settings(z,f)
        covered = min(info["ratio"],f["ratio"]) >= 1.5
        reached = int((maximum>=result["score"]).sum())
        passed = covered and reached == 0 and min(result["margin"],f["margin"]) >= 0
        tests.append(dict(line=line,ratio_a=f["ratio"],ratio_b=info["ratio"],covered=int(covered),
                          margin_a=f["margin"],**result,ge_max=reached,passed=int(passed)))
    return refs,coh,tests


def test():
    bank = locked()
    load("B")
    lines,data = build("B",bank)
    refs,coh,tests = evaluate(lines,data,bank)
    for name,rows in [("B_lines",lines),("B_coherence",coh),("surrogates",refs),("test",tests)]:
        write(name+".csv",rows)
    for row in tests:
        print(row)


if __name__ == "__main__":
    {"train":train,"test":test}[sys.argv[1]]()
