"""Find the best early doublet per field. Score two withheld spacecraft rolls."""
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from camera import ROOT

KEYS = ['kepid','sign','frame','east','north','amplitude','weak','cad0','cad1',
        'ch0','ch1','pairs']
LATE = ['two','three','ch2','ch3','cad2','cad3','repeated']


def coords(g,frame):
    return g[['east','north']].to_numpy() if frame=='sky' else 3.98*g[['dx','dy']].to_numpy()


def select(group, frame='sky'):
    a = group[group.roll==0]
    b = group[group.roll==1]
    if min(len(a),len(b))==0:
        return None
    x,y = coords(a,frame),coords(b,frame)
    m = cKDTree(x).sparse_distance_matrix(cKDTree(y),1.6,output_type='coo_matrix')
    i,j = m.row,m.col
    aa,bb = a.amplitude.to_numpy()[i],b.amplitude.to_numpy()[j]
    ok = np.maximum(aa,bb) <= 1.4*np.minimum(aa,bb)
    ok &= a.channel.to_numpy()[i] != b.channel.to_numpy()[j]
    if not ok.any():
        return None
    i,j = i[ok],j[ok]
    weak = np.minimum(a.score.to_numpy()[i],b.score.to_numpy()[j])
    rank = np.lexsort((b.cadence.to_numpy()[j],a.cadence.to_numpy()[i],-weak))
    k = rank[0]
    east,north = (x[i[k]]+y[j[k]])/2
    left,right = a.iloc[i[k]],b.iloc[j[k]]
    return dict(kepid=int(left.kepid),sign=int(left.sign),frame=frame,east=east,north=north,
                amplitude=np.sqrt(left.amplitude*right.amplitude),weak=weak[k],
                cad0=int(left.cadence),cad1=int(right.cadence),ch0=int(left.channel),
                ch1=int(right.channel),pairs=len(rank))


def predict(events):
    rows = []
    for _,g in events.groupby(['kepid','sign']):
        for frame in ('sky','detector'):
            p = select(g,frame)
            if p is not None:
                rows.append(p)
    return pd.DataFrame(rows,columns=KEYS)


def matches(pred,events):
    xy = coords(events,pred.frame)
    d = np.linalg.norm(xy-[pred.east,pred.north],axis=1)
    ok = (d<=1.6) & events.amplitude.between(pred.amplitude/1.4,pred.amplitude*1.4)
    if pred.kepid == (events.kepid.iloc[0] if len(events) else -1):
        ok &= ~events.channel.isin([pred.ch0,pred.ch1])
    g = events[ok].sort_values(['score','cadence'],ascending=[False,True])
    a,b = g[g.roll==2],g[g.roll==3]
    distinct = bool(len(a) and len(b) and len(set(a.channel)|set(b.channel))>1)
    row = dict(two=len(a),three=len(b),repeated=int(distinct))
    for label,sub in [('2',a),('3',b)]:
        if len(sub):
            row['cad'+label] = int(sub.cadence.iloc[0])
            row['ch'+label] = int(sub.channel.iloc[0])
    return row


def validation(predictions,late):
    rows=[]
    for p in predictions.itertuples(index=False):
        data = late[(late.kepid==p.kepid)&(late.sign==p.sign)]
        rows.append(dict(**p._asdict(),**matches(p,data)))
    return pd.DataFrame(rows,columns=KEYS+LATE)


def null(predictions,late):
    coverage = pd.concat([pd.read_csv(ROOT/f'{s}_coverage.csv') for s in ('early','late')])
    fields = coverage[coverage.status=='ok'].groupby('kepid').agg(rolls=('roll','nunique'),
                                                              area=('pixels','median'))
    fields = fields[fields.rolls==4].sort_values(['area','kepid'])
    ids = fields.index.to_numpy()
    groups = np.array_split(ids,2)
    rng = np.random.default_rng(2026122603)
    shifts = np.vstack([np.r_[rng.permutation(groups[0]),rng.permutation(groups[1])]
                           for _ in range(9999)])
    scores = []
    for sign,frame in [(1,'sky'),(1,'detector'),(-1,'sky'),(-1,'detector')]:
        pred = predictions[(predictions.sign==sign)&(predictions.frame==frame)]
        pred = pred[pred.kepid.isin(ids)]
        changes = np.zeros(len(shifts),int)
        passes = 0
        for p in pred.itertuples(index=False):
            targets = next(g for g in groups if p.kepid in g)
            passed = [k for k in targets if matches(p,late[(late.kepid==k)&(late.sign==sign)])['repeated']]
            changes += np.isin(shifts[:,np.flatnonzero(ids==p.kepid)[0]],passed)
            passes += int(p.kepid in passed)
        scores.append(dict(sign=sign,frame=frame,fields=len(ids),forecasts=len(pred),
                           passes=passes,null_mean=changes.mean(),null_max=changes.max(),
                           rank=(1+np.sum(changes>=passes))/10000))
    return pd.DataFrame(scores)


def main(later):
    early = pd.read_csv(ROOT/'early_images.csv.gz')
    pred = predict(early)
    print(pred.groupby(['sign','frame']).agg(fields=('kepid','size'),pairs=('pairs','sum')))
    file = ROOT/'forecast.csv'
    text = pred.to_csv(index=False,float_format='%.12g')
    if not later:
        file.write_text(text)
        return
    assert text==file.read_text()
    late = pd.read_csv(ROOT/'late_images.csv.gz')
    v = validation(pred,late)
    v.to_csv(ROOT/'validation.csv',index=False,float_format='%.12g')
    print(v.groupby(['sign','frame'])[['two','three','repeated']].sum())
    checks = null(pred,late)
    print(checks)
    checks.to_csv(ROOT/'swaps.csv',index=False,float_format='%.10g')


if __name__ == '__main__':
    main('--late' in sys.argv)
