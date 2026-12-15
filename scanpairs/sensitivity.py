"""Descriptive checks on angle completeness, exclusion of excursions and grouping."""
from compare import *

def study(b,kind,east,north):
    u=b.copy()
    if kind=='only_measured_angles':
        u=u.dropna(subset=['angle']).copy()
        u['group']=(u.g_obs_time.diff()>1.).cumsum()
        med=u.g_flux.median()
        u['deficit_ppm']=1.e6*(1-u.g_flux/med)
        u['unc_ppm']=u.g_flux_error*1.e6/med
    elif kind=='no_flagged_excursions':
        u=u[abs(u.deficit_ppm)<=u.threshold].copy()
    elif kind=='one_visit_per_group':
        u=u.groupby('group',sort=False).head(1).copy()
    elif kind!='main':
        raise ValueError(kind)
    return analyze(u,east,north,62542000,n=0)[0]

def check():
    cat=pd.read_csv(ROOT/'systems.csv')
    visits=pd.read_csv(ROOT/'visits.csv')
    rows=[]
    for kind in ['main','only_measured_angles','no_flagged_excursions','one_visit_per_group']:
        stats=[]
        for r in cat.itertuples():
            m=study(visits[visits.pair==r.pair],kind,r.east,r.north)
            if m.get('eligible',False):stats.append(m)
        s=pd.DataFrame(stats)
        rows.append(dict(method=kind,eligible=len(s),deviation_wins=(s.deviation_ratio>1).sum(),
                     deviation_median=s.deviation_ratio.median(),error_wins=(s.unc_ratio>1).sum(),
                     error_median=s.unc_ratio.median()))
    out=pd.DataFrame(rows)
    print(out.round(3).to_string(index=False))
    out.to_csv(ROOT/'sensitivity.csv',index=False,float_format='%.10g')

if __name__=='__main__':check()
