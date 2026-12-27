"""Offline cross-check from individual line measurements using least squares by SVD."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
v = np.arange(-10,11)
cols = [f'v{j:+d}' for j in v]
groups = ['Fe','Ni+Ti','Ni','Ti']
labels = ['train','test','Ni','Ti']


def read(name):
    return pd.read_csv(ROOT/(name+'.csv'))


def check(x,y,tol=1.e-8):
    np.testing.assert_allclose(x,y,atol=tol,rtol=0.)


d = read('exposures')
cat = read('manifest')
assert len(cat)==len(d)==84 and cat.accepted.all() and cat.id.is_unique and cat.sha256.is_unique
assert (cat.snr>=60).all() and (cat.exposure==300).all()
period = (2459770.4105-2453988.80339)/2606
check((cat.bjd-2453988.80339-d.orbit*period)*1440,d.minutes,1.e-6)
assert d[d.depth>0].groupby('night').size().tolist()==[19,19]
lines = read('lines')
use = lines.coverage.copy()
for day in [11,31]:
    a = lines[f'depth_{day}']
    use &= a.between(.1,.9) & (lines[f'edge_{day}']<=.30*a)
assert use.equals(lines.selected)
p = pd.read_csv(ROOT/'individual.csv.gz')
assert set(p.line)==set(lines.line[use]) and not p.duplicated(['line','exp']).any()
assert len(p)==84*226 and use.sum()==226
p = p.merge(lines[['line','element']],on='line')
averages = p.groupby(['exp','element'])[cols].mean()
profiles = read('profiles')
for product in ['sky','raw']:
    frame = profiles.loc[profiles['product']==product].set_index(['exp','element']).sort_index()
    if product=='sky':
        check(averages,frame[cols],1.e-12)
    check(frame.n,p.groupby(['exp','element']).size())


def prepare(day,case):
    rows = d.loc[d.night==day]
    if case=='faint' and day==11:
        rows = rows.iloc[:-1]
    if case in ('ingress','egress'):
        t = rows.minutes*(-1 if case=='ingress' else 1)
        rows = rows[~t.between(25.96,56.96)]
    prof = profiles[profiles['product']=='raw'] if case=='raw' else p
    values = []
    for group in groups:
        a = prof[prof.element.isin(group.split('+'))].copy()
        if case=='raw':
            a = a.loc[a.index.repeat(a.n)]
        values.append(a.groupby('exp')[cols].mean().loc[rows.exp].to_numpy())
    return rows,(1-rows.depth.values[:,None,None])*np.stack(values,axis=2)


def solve(a,b):
    return np.linalg.lstsq(a,b,rcond=1.e-11)[0]


def build(rows,speed,case):
    # Evaluate a piecewise linear basis at each shifted pixel.
    knots = np.arange(-14,15)
    u = rows.velocity.values*speed/3.05
    local = np.stack([np.interp(v[None,:]-u[:,None],knots,y) for y in np.eye(29)],axis=2)
    depth = rows.depth.values
    x = np.kron(-depth[:,None],np.eye(21))
    trend = np.vander(rows.minutes.values/120,2+int(case=='time'))
    limb = np.vander(rows.mu.values-.5,2+int(case=='curvature'))
    patch = -depth[:,None,None,None]*local[:,:,:,None]*limb[:,None,None,:]
    b = np.column_stack((np.kron(trend,np.eye(21)),patch.reshape(len(x),-1)))
    block = np.arange(len(rows))//3
    weights = []
    for j in range(-1,block[-1]+1):
        kept = np.repeat(block!=j,21)
        z = np.zeros_like(x)
        z[kept] = x[kept]-b[kept]@solve(b[kept],x[kept])
        weights.append(((block!=j)&(depth==0),z.T,z.T@z))
    return b,weights


def estimate(weights,y,signs=None):
    f = []
    for out,r,g in weights:
        template = y[out].mean(axis=0)
        numerator = r@y.reshape(r.shape[1],-1)
        if signs is not None:
            template = template@signs
            numerator = numerator@signs
        f.append((template*numerator).sum(0)/(template*(g@template)).sum(0))
    return f[0],np.std(f[1:],axis=0)*np.sqrt(len(f)-2),np.array(f[1:])


def selected(f,err):
    return (f[0]>3*err[0])&(f[1]>3*err[1])&(f[0]<2*f[1])&(f[2]>0)&(f[3]>0)


data = {(day,c):prepare(day,c) for day in (11,31) for c in read('coefficients').case.unique()}
sims = {}
rng = np.random.default_rng(189733)
for day in (11,31):
    r,y = data[day,'primary']
    block = np.arange(len(r))//3
    signs = np.vstack((np.ones((1,2048)),rng.choice([-1.,1.],size=(block[-1]+1,2048))))
    for true in [3.05,3.50]:
        b,_ = build(r,true,'primary')
        baseline = (b@solve(b,y.reshape(-1,4))).reshape(y.shape)
        sims[day,true] = (baseline,y-baseline,block,signs)

coeff = read('coefficients').set_index(['case','night','mask'])
omit = read('omissions').set_index(['case','night','mask','block']).sort_index()
forecasts = read('forecasts').set_index(['case','mask'])
weights = {}


def audit(case,speed,scan=None):
    vals,err = [],[]
    for day in (11,31):
        r,y = data[day,case]
        b,w = build(r,speed,case)
        if scan is not None and speed in (3.05,3.30,3.50):
            weights[day,speed] = w
        f,e,j = estimate(w,y)
        yy = y.reshape(-1,4)
        residual = yy-b@solve(b,yy)
        x = w[0][1].T@y[w[0][0]].mean(axis=0)
        base = (residual**2).sum(0)
        info = (x**2).sum(0)
        if day==11:
            beta = f[0]
        else:
            gain = 1-((residual-beta*x)**2).sum(0)/base
        ix = [0] if day==11 else [1,2,3]
        vals.extend(f[ix])
        err.extend(e[ix])
        if scan is not None:
            clean = estimate(w,sims[day,3.05][0])[0]
            for i in ix:
                name = labels[i]
                check([f[i],e[i],base[i],clean[i]],[scan[name+k] for k in ('','_error','_sse','_clean')])
            continue
        for i,group in enumerate(groups):
            row = coeff.loc[case,day,group]
            check([f[i],e[i],base[i],info[i]],[row.coefficient,row.error,row.base_sse,row.projected_power])
            check(j[:,i],omit.loc[(case,day,group),'coefficient'])
            if day==31:
                check(gain[i],forecasts.loc[(case,group),'error_reduction'])
    if scan is not None:
        check(gain[1],scan.gain)
        assert selected(np.array(vals),np.array(err))==scan.passed


for c in read('coefficients').case.unique():
    audit(c,3.5 if c=='rotation' else 3.05)
for _,row in read('speeds').iterrows():
    audit('primary',row.speed,row)
assert not forecasts.loc[('primary','Ni+Ti'),'passed']
print('Individual profiles, eight fits, omitted blocks, forecasts and speed scan agree.')


def replay(true,assumed,add):
    # The simulation is affine in 14 or 15 independent block signs.
    # Work in that small basis before expanding to all 2,048 realizations.
    estimates,errors = [],[]
    for i,day in enumerate([11,31,31,31]):
        baseline,noise,block,signs = sims[day,true]
        rows = data[day,'primary'][0]
        depth = rows.depth.values[:,None,None]
        basis = np.eye(len(signs)-1)[block]
        w = np.concatenate((baseline[:,:,i,None],noise[:,:,i,None]*basis[:,None,:]),axis=2)
        if add=='moving':
            u = v[None,:]-rows.velocity.values[:,None]
            w[:,:,0] -= depth[:,:,0]*.1*np.exp(-u**2/12.5)
        else:
            w *= (1-depth)/(1+(float(add)-1)*depth)
        f,e,_ = estimate(weights[day,assumed],w,signs)
        estimates.append(f)
        errors.append(e)
    return np.stack(estimates),np.stack(errors)


for _,r in read('recovery').iterrows():
    f,e = replay(3.05,3.05,r.model)
    assert r.draws==2048 and selected(f,e).sum()==r.passed
    for i,key in enumerate(labels):
        check(np.quantile(f[i],[.025,.5,.975]),[r[key+'_'+s] for s in ('low','median','high')])
        assert (f[i]>3*e[i]).sum()==r[key+'_passed']
for row in read('mismatch').itertuples():
    f,e = replay(row.generated,row.assumed,row.added)
    assert row.draws==2048 and selected(f,e).sum()==row.passed
    check(np.median(f[:2],axis=1),[row.train,row.test])
print('All 17 sets of 2,048 recovery and rotation controls agree.')
