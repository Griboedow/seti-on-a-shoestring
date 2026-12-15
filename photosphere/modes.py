"""Exploratory test of magnitude-dependent 2MASS colour shifts in an independent field."""
from sample import A, B, ROOT, REPO, SCR, old, standards, field, save, np, pd, sys
from field import features, robust
from atlas import mad
from atlas_data import VIZ, fetch
from scipy.spatial import cKDTree
import io


def groups():
    d = field(True)
    sample = d[d.pool & ~d.id.isin(standards().id) & d.bp_rp.between(2.5,3.1)
               & d.MG.between(9.3,12.)].copy()
    rng = np.random.default_rng(2026121502)
    train = sample[sample.Gmag.between(13.8,15.2) & (rng.random(len(sample))<.75)]
    bright = sample[sample.Gmag<13.]
    faint = sample[(~sample.id.isin(train.id)) & sample.Gmag.between(13.,15.2)].copy()
    middle = faint[faint.Gmag.between(13.,13.8,inclusive='left')].sample(n=600,random_state=20261215)
    validate = faint[faint.Gmag.between(13.8,15.2)].sample(n=600,random_state=20261215)
    others = d.loc[[B,*standards().iloc[1:].id,*old()]]
    out = pd.concat([bright.assign(sample='bright'),middle.assign(sample='middle'),
                     validate.assign(sample='faint'),others.assign(sample='named')])
    assert not set(out.id) & set(train.id) and out.id.is_unique
    print('training',len(train), 'bright',len(bright),'tests',len(out),flush=True)
    return train,out


def catalog(x):
    a = x[x['sample']=='bright']
    matched, inputs = [], []
    # The first 65 were retrieved together. Thereafter use smaller batches
    # to avoid timeouts in the multi-position VizieR query.
    for i in [0,*range(65,len(a),10)]:
        g = a.iloc[i:i+(65 if i==0 else 10)]
        ra = (g.RA_ICRS - 16*g.pmRA/(3.6e6*np.cos(np.deg2rad(g.DE_ICRS))))%360.
        dec = g.DE_ICRS-16*g.pmDE/3.6e6
        positions = ''.join(f'{r:.8f} {d:+.8f}\n' for r,d in zip(ra,dec))
        p = f'modes_{i:03}.tsv'
        args = {'-source':'II/246/out','-c':'<<\n'+positions,'-c.rs':4,'-out.add':'_q,_r',
                '-out.max':'unlimited','-out':'2MASS,Kmag,Qflg,Rflg,Bflg,Cflg'}
        inputs.append(fetch(p,VIZ,args))
        lines = [l for l in (SCR/p).read_text(encoding='utf-8').splitlines() if l.strip() and not l.startswith('#')]
        use = [lines[0]] + [line for line in lines[1:] if line.split('\t',1)[0].strip().isdigit()]
        v = pd.read_csv(io.StringIO('\n'.join(use)),sep='\t',dtype=str).apply(lambda s:s.str.strip())
        v['id'] = g.id.to_numpy()[v._q.astype(int)-1]
        v = v[v['2MASS']==v.id.map(g['2MASS'].str.strip())].copy()
        assert np.allclose(v.Kmag.astype(float),v.id.map(g.Ksmag),equal_nan=True)
        matched.append(v)
    q = pd.concat(matched).set_index('id')
    assert q.index.is_unique
    save(pd.DataFrame(inputs),'mode_inputs.csv')
    return q


def predict(train, tests, mode):
    # Training membership uses apparent G only for the brightness range.
    # Keep the predictor independent of apparent brightness and infrared colours.
    a,b = features(train,mode), features(tests,mode)
    j = cKDTree(a).query(b,k=350)[1]
    out = tests[['id','sample','bp_rp','g_rp','MG','Gmag','RPmag','Ksmag']].copy()
    for band in ['J','H','Ks','W2']:
        y = (train.RPmag-train[band+'mag']).to_numpy()
        use = np.isfinite(y) & train['e_'+band+'mag'].between(.001,.06).to_numpy()
        pred = []
        for loc,idx in zip(b,j):
            ids = idx[use[idx]]
            assert len(ids)>100
            x = np.column_stack([np.ones(len(ids)),a[ids]-loc])
            pred.append(robust(x,y[ids])[0])
        estimated = tests.RPmag - np.array(pred)
        valid = tests['e_'+band+'mag'].between(.001,.06)
        out['delta_'+band] = (estimated-tests[band+'mag']).where(valid)
        if band=='Ks':
            out['pred_Ks'] = estimated
    return out


def summary(d, mode):
    # Resample whole stars, with only one matched row per source.
    rng = np.random.default_rng(2026121503)
    rows = []
    bright = d[d['sample']=='bright']
    clean = bright[(bright.Cflg=='000') & (bright.Qflg=='AAA') & (bright.Bflg=='111')]
    subsets = {'bright_all':bright, 'clean_1':clean[clean.Rflg.str[-1]=='1'],
               'clean_2':clean[clean.Rflg.str[-1]=='2'],
               'near_switch':bright[bright.pred_Ks.between(7.6,8.5)],
               'above_switch':bright[bright.pred_Ks.between(8.55,9.20)],
               'middle':d[d['sample']=='middle'],'faint':d[d['sample']=='faint'],
               'earlier':d.loc[old()],'new':d.loc[standards().id.iloc[1:]],'B':d.loc[[B]]}
    for label,q in subsets.items():
        rec = dict(method=mode,group=label,n=len(q),pred_Ks=q.pred_Ks.median())
        for name in ['J','H','Ks','W2','Ks_J','Ks_H','Ks_W2']:
            bands = name.split('_')
            v = q['delta_'+bands[0]].copy()
            if len(bands)==2:
                v -= q['delta_'+bands[1]]
            v = v.dropna().to_numpy()
            if not len(v):
                continue
            rec['n_'+name] = len(v)
            rec[name] = np.median(v)
            rec[name+'_mad'] = mad(v)
            if name in ['Ks','Ks_J','Ks_W2']:
                it = np.median(rng.choice(v,size=(2000,len(v)),replace=True),axis=1)
                rec[name+'_low'],rec[name+'_high'] = np.quantile(it,[.025,.975])
        rows.append(rec)
    return rows


def run():
    train, tests = groups()
    q = catalog(tests)
    rows = []
    for method in ['optical','two_coords']:
        out = predict(train,tests,method).join(q[['Rflg','Bflg','Cflg','Qflg','_r']])
        rows.extend(summary(out,method))
        if method=='optical':
            save(out,'mode_stars.csv')
    d = pd.DataFrame(rows)
    save(d,'mode_summary.csv')
    print(d[['method','group','n','pred_Ks','J','H','Ks','Ks_low','Ks_high','W2','Ks_J','Ks_W2']].round(4).to_string(index=False))


if __name__ == '__main__':
    run()
