"""Which end of the earlier colour transfer drives the D6 shift?"""
from sample import A, B, ROOT, REPO, SCR, old, standards, save, np, pd, sys
from atlas import mad
from compare import control, candidate


def run():
    refs = pd.read_csv(REPO/'secondary'/'anchor_stars.csv',dtype={'id':str})
    d = refs.pivot(index='id',columns='band',values='predicted_w2')
    d['GJH'] = d[['G','J','H']].median(axis=1)
    modes = pd.read_csv(ROOT/'read_modes.csv',dtype={'id':str,'rd_flg':str}).set_index('id')
    delta = modes.k_m_stdap-modes.k_m
    d['aperture'] = d.Ks+delta
    # Keep the original colour terms fixed under aperture substitutions.
    # At the mode transition the available long frames are selected for no saturation.
    priors = control.pool(control.data(),6)
    b = pd.read_csv(REPO/'secondary'/'photometry.csv',dtype={'id':str})
    results = []
    for label,idx in [('all',old()),('has_aperture',d.index[d.aperture.notna()]),
                      ('short_and_aperture',d.index[d.aperture.notna() & (modes.loc[d.index].rd_flg.str[-1]=='1')])]:
        for normal in (['G','GJH'] if label=='all' else ['aperture']):
            for cm,tm in [('Ks','Ks'),('Ks',normal),(normal,'Ks'),(normal,normal)]:
                v = priors[priors.id.isin(idx)].copy()
                v['mJy'] = v.flux*10.**(.4*(v.id.map(d[cm])-d.loc[B,tm]))
                assert v.mJy.notna().all()
                f = control.spectrum(v,6)
                for rel in ['dr1','qr3']:
                    g = candidate(b,rel)
                    score = np.median(g.flux/f(g.wave))
                    results.append(dict(group=label,alternative=normal,control_anchor=cm,star_anchor=tm,
                              release=rel,n_stars=v.id.nunique(),ratio=score))
    out = pd.DataFrame(results)
    before = pd.read_csv(REPO/'secondary'/'anchors.csv').query('det==6')
    for r in out.query("group=='all' and control_anchor==star_anchor").itertuples():
        expected = before[(before.release==r.release)&(before.band==r.control_anchor)].ratio.item()
        assert abs(r.ratio-expected)<1.e-7
    save(out, 'transfer.csv')
    print(out[out.release=='dr1'].round(6).to_string(index=False))


if __name__ == '__main__':
    run()
