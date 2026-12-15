"""Explore how often the field has comparably bright W3 and faint W2 entries."""
import numpy as np
import pandas as pd
from astropy.table import Table
from w2_motion import ROOT


def run():
    old = ROOT.parent / 'companion'
    field = Table.read(old / 'data' / 'field.tbl', format='ascii.ipac').to_pandas()
    field = field[(field.dist >= 150) & (field.w3snr >= 5) & (field.cc_flags.str[2] == '0')].copy()
    fit = pd.read_csv(old / 'robust.csv').iloc[0]
    profile = pd.read_csv(old / 'spatial_fit.csv').query('band==3 and radius==5 and order==3').iloc[0]
    measured = pd.read_csv(ROOT / 'w2_image.csv').query("mode=='main' and injected==0").measured_B.item()
    phot = pd.read_csv(ROOT.parent / 'twins' / 'allwise.csv', dtype={'id':str})
    a = phot[phot.id == '6790307049748417792'].iloc[0]
    b = phot[phot.id == '6790307118467895040'].iloc[0]
    qstar = 10**(-.4*(b.W3mag+.327-a.W3mag))
    rows = []
    for model, w3 in [('all_leakage',profile.required),('on_star',fit.star-qstar),
                      ('two_source',fit.neighbor)]:
        threshold = a.W3mag-2.5*np.log10(w3)
        for q in [measured,.01,.02,.025,.04]:
            limit = b.W2mag-2.5*np.log10(q)
            for clear in [False,True]:
                cond = field.w3mpro <= threshold
                if clear:
                    cond &= field.cc_flags.str[1]=='0'
                t = field[cond]
                rows.append(dict(model=model,w3_at_most=threshold, w2_ratio=q,w2_at_least=limit,
                            w2_clear=clear,n=len(t),w2_missing=t.w2mpro.isna().sum(),
                            as_faint_w2=(t.w2mpro>=limit).sum(),reddest_w2=t.w2mpro.max(),
                            min_colour=limit-threshold,as_red=(t.w2mpro-t.w3mpro>=limit-threshold).sum()))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / 'w2_colours.csv',index=False,float_format='%.9g')
    print(out[~out.w2_clear].round(4).to_string(index=False))


if __name__ == '__main__':
    run()
