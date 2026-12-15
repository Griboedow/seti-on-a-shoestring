"""Read-only consistency checks on the released small tables and forecast partitions."""
from service import *
from tests import readall,compare


def main():
    old,links=load("baseline.csv"),load("matches.csv")
    assert len(old)==274 and len(links)==276
    assert len({r["dr4"] for r in links})==276 and all(r["match"]=="probable" for r in links)
    assert sum(r["role"]=="target" for r in old)==62
    assert sum(r["role"]=="control" for r in old)==212
    indicators=readall()
    for frozen in load("tests.csv"):
        _,now=compare(indicators,frozen["endpoint"])
        assert all(abs(num(frozen,k)-float(v))<1e-10 for k,v in now.items() if k!="endpoint")
    assert len(load("epochs.csv"))==117 and all(r["status"]=="ok" for r in load("epochs.csv"))
    assert {r["code"] for r in load("epochs.csv") if r["flag"]=="1"}=={"C48","C05_1","BH1"}
    assert len(load("orbit_injections.csv"))==53*36
    valid=load("c48_validation.csv")
    a=np.array([num(r,"predicted_mas") for r in valid])
    b=np.array([num(r,"measured_mas") for r in valid])
    check=next(r for r in load("epochs.csv") if r["code"]=="C48")
    assert len(a)==30 and abs(a@b/(a@a)-num(check,"valid_scale"))<1e-7
    assert abs((2*a@b-a@a)-num(check,"valid_gain"))<1e-7
    assert len(load("positions.csv"))==8 and len(load("measured.csv"))==16
    assert all(r["status"]=="ok" and r["passes"]=="0" for r in load("joint.csv"))
    train=load("rvs_training.csv")
    spec=load("rvs_forecasts.csv")
    frozen=load("rvs_frozen.csv")
    tests=load("rvs_validation.csv")
    assert len(train)==len(tests)==4 and {r["code"] for r in tests if r["passes"]=="1"}=={"BH1"}
    for row in train:
        code=row["code"]
        original=[r for r in spec if r["code"]==code and r["mode"]==row["mode"]]
        index=lambda part:{x["transit_id"]:x for x in original if x["part"]==part}
        tagged={r["transit_id"]:r for r in frozen if r["code"]==code}
        actual=[r for r in load("rvs_visits.csv") if r["code"]==code]
        result=next(t for t in tests if t["code"]==code)
        assert not (set(index("train"))&set(index("valid")))
        assert set(tagged)==set(index("valid"))
        for tid,t in tagged.items():
            r=index("valid")[tid]
            assert abs(num(t,"v")-num(row,"gamma")-num(row,"sign")*num(r,"dv_plus"))<1.e-7
        assert all(abs(num(x,"v")-num(tagged[x["transit_id"]],"v"))<1.e-7 for x in actual)
        assert len(actual)==num(result,"n")
        assert abs(sum(num(z,"gain") for z in actual)-num(result,"difference"))<1.e-7
    assert len(load("rvs_injections.csv"))==1350
    print("All catalogue, epoch, image and spectral checks passed.")


if __name__=="__main__":
    main()
