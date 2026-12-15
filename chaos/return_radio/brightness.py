"""A paired sensitivity test with the same absolute or same relative intervention."""
from concurrent.futures import ProcessPoolExecutor
import json
from acquire import HERE, inputs
from search import raw, locked
from receiver import trains, check
from inject import add, parameters

SETTINGS = ((32,.04), (96,.04), (32,.12))


def hashes():
    return {f:inputs.digest(HERE/f) for f in ("lock.json", "recovery.csv", "brightness.py", "brightness_plan.md")}


def group(job):
    files, lookup = job
    g = files[0]["group"]
    data = raw(files, lookup)
    out = []
    for tile in [(9*g+j)%32 for j in (0,8,16,24)]:
        x = [scan[:,:,16*tile:16*(tile+1)] for scan in data]
        p = parameters(g,tile)
        row = [trains(z) if i%2 else None for i,z in enumerate(x)]
        for a,d in SETTINGS:
            for i in (0,2,4):
                row[i] = trains([add(z,[63841,g,tile,i,j],p,"driven",d,a)[0] for j,z in enumerate(x[i])])
            result, _ = check(row,None,[53176,g,tile])
            out.append(dict(group=g,tile=tile,amplitude=a,offset=d,
                            **{k:result[k] for k in ("covered","feasible","preliminary","ge_b","ge_c",
                                                      "passed","ac_b","ac_c","irregular")}))
    return out


if __name__ == "__main__":
    locked()
    path = HERE/"brightness_lock.json"
    if path.exists():
        assert json.loads(path.read_text()) == hashes()
    else:
        path.write_text(json.dumps(hashes(),indent=2)+"\n")
    seq = inputs.schedule()
    lookup = {r["key"]: r["sha256"] for r in inputs.read(HERE/"manifest.csv")}
    jobs = [(seq[i:i+6],lookup) for i in range(0,len(seq),6)]
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(group,jobs))
    rows = [r for result in out for r in result]
    inputs.save(HERE/"brightness.csv",rows)
    for i, setting in enumerate(SETTINGS):
        print(setting,{k:sum(r[k] for r in rows[i::3]) for k in ("covered","feasible","passed","irregular")})
