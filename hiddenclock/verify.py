"""Cross-check folded window maximization and interval geometry on small inputs."""
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.special import rel_entr

from clock_search import HERE, window, DT, choose, evaluate
from correct import midpoint
from extract import flags


def brute(t,periods):
    best = None
    n = len(t)
    for k,p in enumerate(periods):
        phase = np.sort((t-100)%p)
        spans = []
        for start in phase:
            dist = (phase-start)%p
            values = dist[dist<=1.5*DT]
            spans.append((len(values),(start+max(values)/2)%p))
        m = max(m for m,j in spans)
        offset = next(j for i,j in spans if i==m)
        f = 1.5*DT/p
        gain = rel_entr(m,n*f)+rel_entr(n-m,n*(1-f)) if m>n*f else 0
        if best is None or gain>best[3]:
            best = (p,offset,m,gain,k)
    return best


def test_window():
    rng = np.random.default_rng(202612)
    for n in (6,20,80):
        phases = rng.uniform(110.,500.,n)
        periods = np.sort(rng.uniform(.75,12,100))
        np.testing.assert_allclose(window(phases,periods),brute(phases,periods),atol=1.e-9)
    crossing = np.array([-.011,0.,.003,.009,.012,.013])+100+np.arange(6)*2
    p = window(crossing,[2.])
    np.testing.assert_allclose(p[:3],[2.,.001,6],atol=1.e-9)
    a = np.array([1.,4.,0.])
    assert flags(a,np.array([12.,12.,8.]),np.array([5.,0.,300.]),np.ones(3)).tolist()==[True,False,False]
    arr = np.column_stack((crossing,np.arange(6),np.arange(6)))
    assert not choose(arr[:5])['forecast']
    # Several detections on one cycle cannot supply five votes.
    followup = np.column_stack((np.full(7,104.),np.arange(7),np.arange(7)))
    pp = dict(period=2.,offset=0.,forecast=True)
    assert evaluate(followup,pp,55,rng)['votes']==1


def test_intervals():
    rng = np.random.default_rng(2781)
    for _ in range(32):
        p = rng.uniform(.8,11.)
        cycles = np.sort(rng.choice(np.arange(2,90),size=10,replace=False))
        error = rng.uniform(-.45,.45,10)*DT
        t = 100+cycles*p+.2+error
        arr = np.column_stack((t,cycles,cycles))
        pred,used = midpoint(arr,dict(period=p,offset=.2,forecast=True))
        assert used
        A = np.column_stack((np.ones(len(t)),cycles))
        endpoints=[]
        for direction in [-1,1]:
            sol = linprog([0,direction],A_ub=np.vstack((A,-A)),
                          b_ub=np.r_[t+DT/2,-t+DT/2],
                          bounds=[(None,None),(.75,12.)])
            assert sol.success
            endpoints.append(sol.x[1])
        np.testing.assert_allclose(pred['period'],np.mean(endpoints),atol=1e-8)
        x = (t-100-pred['offset'])/pred['period']
        assert np.all(abs(x-np.rint(x))*pred['period']<=DT/2+1e-9)


def saved():
    for stage in ['early','late']:
        c = pd.read_csv(HERE/f'{stage}_coverage.csv')
        e = pd.read_csv(HERE/f'{stage}_events.csv')
        assert len(e)==c.hits.sum()
        assert np.all((abs(e.clean)<=3)&(e.cosine>=.8)&(e.restored>=8)&(e.removed>0))
        assert not e.duplicated(['kepid','cadence']).any()
    assert pd.read_csv(HERE/'forecast.csv').forecast.sum()==0
    file = HERE/'interval_trials.csv.gz'
    if file.exists():
        d = pd.read_csv(file)
        expected = (abs(d.drift)<=1)&(d.later_offset<=1)&d.passed
        assert np.array_equal(expected,d.recovered)
        s = pd.read_csv(HERE/'intervals.csv')
        for r in s.itertuples():
            q = d[(d.occupancy==r.occupancy)&(d.jitter==r.jitter)&(d.estimator==r.estimator)]
            assert len(q)==r.trials and q.passed.sum()==r.passes and q.recovered.sum()==r.correct


def predictions():
    from soft import stats
    from ambiguity import summary
    d = pd.read_csv(HERE/"soft_trials.csv.gz")
    assert len(d)==19200 and not d.duplicated(["kepid","seed","case"]).any()
    assert not (d.refit.astype(bool)&d.feasible.astype(bool)).any()
    for prefix in ["mid_", "soft_"]:
        good = ((abs(d[prefix+"drift"])<=1) & (d[prefix+"later_offset"]<=1)
                & d[prefix+"passed"])
        np.testing.assert_array_equal(good, d[prefix+"recovered"])
    pd.testing.assert_frame_equal(stats(d),pd.read_csv(HERE/"soft.csv"),
                                  check_dtype=False,check_exact=False)
    g = pd.read_csv(HERE/"ambiguity_trials.csv.gz")
    assert len(g)==9600 and not g.duplicated(["kepid","seed","case","window"]).any()
    totals = summary(g).reset_index()
    pd.testing.assert_frame_equal(totals, pd.read_csv(HERE/"ambiguity.csv"),
                                  check_dtype=False,check_exact=False)
    q = g[g.phases>0]
    assert (q[["low_slack_s","high_slack_s"]] >= -1e-4).all().all()
    np.testing.assert_array_equal(q.ambiguous, q.low*(1+DT/800)<q.high*(1-DT/800))
    joined = q.pivot(index=["kepid","seed","case"],columns="window",values="width")
    assert not (joined.both > joined.early+1.e-7).any()
    assert (g.loc[(g["case"]=="steady")&g.eligible,"phases"]==1).all()


if __name__=='__main__':
    test_window()
    test_intervals()
    saved()
    predictions()
    print('Checked exact folds, cycle votes, charge flags and interval fits.')
