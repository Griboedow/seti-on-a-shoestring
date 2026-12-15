"""Local, optically selected calibrations with out-of-sample residuals."""
from sample import A, B, ROOT, REPO, SCR, old, standards, field, save, np, pd
from scipy.spatial import cKDTree
from atlas import mad


def selection():
    d = field(True)
    m = [A, *standards().id, *old()]
    names = d.loc[m].copy()
    names['sample'] = ['primary', 'secondary'] + ['new']*20 + ['earlier']*20
    pool = d[d.pool & ~d.id.isin(m)].copy()
    rng = np.random.default_rng(2026121501)
    split = rng.random(len(pool))
    train = pool[split >= .25].copy()
    test = pool[split < .25].nsmallest(1000, 'distance2').copy()
    assert not (set(train.id)&set(test.id) or set(train.id)&set(m) or set(test.id)&set(m))
    test['sample'] = 'validation'
    print('Train', len(train), 'validation', len(test), 'named', len(names))
    return train, pd.concat([names, test])


def features(d, mode):
    a = [d.bp_rp/.08, d.g_rp/.025, d.MG/.35]
    if mode == 'brightness':
        a.extend([d.Gmag/.55, d.abs_beta/45.])
    elif mode == 'two_coords':
        a = [a[0], a[2]]
    return np.column_stack(a)


def robust(x, y):
    """Local median regression approximation with Huber iterations."""
    weight = np.ones(len(y))
    for _ in range(6):
        coeff = np.linalg.solve((x.T*weight)@x, (x.T*weight)@y)
        diff = y - x@coeff
        scale = max(mad(diff), .001)
        weight = np.minimum(1., 1.5*scale/np.maximum(abs(diff), 1.e-9))
    return coeff[0]+np.median(diff), scale


def fit(train, test, mode='optical', k=600):
    a, b = features(train, mode), features(test, mode)
    t = cKDTree(a)
    idx = t.query(b, k=k)[1]
    output = test[['id', 'sample', 'distance2', 'bp_rp', 'g_rp', 'MG', 'RPmag', 'Gmag',
                   'Jmag', 'Hmag', 'Ksmag', 'W2mag', 'W3mag', 'e_Ksmag', 'e_W2mag', 'e_W3mag']].copy()
    for ref, col in [('RP','J'), ('RP','H'), ('RP','Ks'), ('RP','W2'), ('RP','W3'),
                     ('Ks','W2'), ('Ks','W3')]:
        colour = (train[ref+'mag'] - train[col+'mag']).to_numpy()
        limit = .20 if col == 'W3' else .06
        use = train['e_'+col+'mag'].between(.001, limit).to_numpy() & np.isfinite(colour)
        if ref == 'Ks':
            use &= train.e_Ksmag.between(.001,.06).to_numpy()
        estimates = []
        for x,j in zip(b,idx):
            ids = j[use[j]]
            assert len(ids) >= 70
            choice = np.column_stack([np.ones(len(ids)), a[ids]-x])
            mu, scale = robust(choice, colour[ids])
            estimates.append((len(ids),mu,scale))
        name = ref+'_'+col
        count, coeff, scale = np.array(estimates).T
        output[name+'_pred'] = test[ref+'mag']-coeff
        output[name+'_err'] = scale
        output[name+'_delta'] = output[name+'_pred'] - test[col+'mag']
    return output


def describe(frame, mode):
    target = frame.loc[B]
    valid = frame[frame['sample']=='validation']
    r = pd.read_csv(REPO/'companion'/'robust.csv').iloc[0].star
    measured = frame.loc[A, 'W3mag']-2.5*np.log10(r)
    rows = []
    for v in ['RP_J','RP_H','RP_Ks','RP_W2','RP_W3','Ks_W2','Ks_W3']:
        label = v.split('_')[1]
        req = valid[v+'_delta'].notna()
        groups = [('available',req)]
        if label == 'W3':
            groups += [('survey_error',req & valid.e_W3mag.between(.001, .12)),
                       ('matched_error',req & valid.e_W3mag.between(.04, .07))]
        for group,mask in groups:
            y = valid.loc[mask, v+'_delta']
            q = target[v+'_delta']
            corrected = target[v+'_pred']-measured if label=='W3' else np.nan
            rows.append(dict(mode=mode, estimate=v, cut=group, n=len(y),
                            median=np.median(y), mad=mad(y), p05=y.quantile(.05), p95=y.quantile(.95),
                            predicted=target[v+'_pred'], actual=target[label+'mag'], residual=q,
                            count_as_high=int((y>=q).sum()), count_as_low=int((y<=q).sum()),
                            two_source=measured if label=='W3' else np.nan, two_source_resid=corrected,
                            count_as_high_two_source=int((y>=corrected).sum()) if label=='W3' else np.nan))
    return rows


def run():
    train, test = selection()
    notes = []
    variants = []
    for tag,k in [('optical',600), ('brightness',600), ('two_coords',600), ('optical',250)]:
        method = tag+str(k)
        result = fit(train, test, tag, k)
        notes.extend(describe(result,method))
        named = result[result['sample']!='validation'].copy()
        variants.append(named.assign(method=method))
        if method=='optical600':
            save(named,'reference.csv')
            view = result[result['sample']=='validation']
            save(view[['id','distance2','bp_rp','g_rp','Gmag','MG','e_W3mag',
                       *[z for z in view if z.endswith('_delta')]]], 'held_out.csv')
            print(named.groupby('sample')[[k for k in named if k.endswith('_delta')]].median().round(5).to_string())
    df = pd.DataFrame(notes)
    save(df, 'validation.csv')
    save(pd.concat(variants, ignore_index=True)[['method','id','sample','RP_Ks_pred','RP_W2_pred',
                                               'Ks_W2_pred','RP_W3_pred','Ks_W3_pred']], 'variants.csv')
    print(df.query("cut=='available'")[['mode','estimate','n','predicted','residual','mad',
          'count_as_high','two_source_resid','count_as_high_two_source']].round(5).to_string(index=False))


if __name__ == '__main__':
    run()
