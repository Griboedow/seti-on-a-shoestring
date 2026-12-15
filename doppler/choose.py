"""Choose HARPS nights without looking at pixel fluxes."""
import numpy as np,pandas as pd
from catalog import ROOT
def select():
    x=pd.read_csv(ROOT/'visits.csv')
    x=x[(x.snr>=4)&(x.em_res_power>=100000)&(x.t_exptime>=25)&(x.em_min<4.9e-7)&(x.em_max>6.86e-7)].copy()
    # Do not use the single GJ 3470 spectrum with an unrelated target name.
    x=x[~((x.hostname=='GJ 3470')&(x.target_name=='HD85512'))]
    x['night']=np.floor(x.t_min-.5).astype(int)
    x=x.sort_values(['snr','t_min','dp_id'],ascending=[False,True,True]).drop_duplicates(['hostname','night'])
    x=x[x.groupby('hostname').night.transform('size')>=48].sort_values(['hostname','t_min']).reset_index(drop=True)
    x['split']=np.where(x.groupby('hostname').cumcount()<x.groupby('hostname').night.transform('size')//2,'early','late')
    # Finish a complete system before moving to the next. First choose a
    # temperate system to exercise long-orbit tracking on lower S/N spectra.
    priority=['TOI-700','HD 39091','K2-18','LHS 1140','L 98-59','HD 15337','GJ 1132','GJ 3470','GJ 1214','GJ 436']
    x['priority']=x.hostname.map({k:j for j,k in enumerate(priority)}).fillna(11)
    x=x.sort_values(['priority','hostname','t_min'])
    x.to_csv(ROOT/'selection.csv',index=False)
    y=pd.read_csv(ROOT/'stars.csv')
    y=y[y.hostname.isin(x.hostname)].copy()
    y['group']=np.where(y.pl_orbeccen<=.02,'low_e','approximate')
    y['kp']=np.cbrt(2*np.pi*1.3271244e11*y.st_mass/(y.pl_orbper*86400))*np.sin(np.deg2rad(y.pl_orbincl))
    y.to_csv(ROOT/'orbits.csv',index=False)
    print(x.groupby(['hostname','split']).size().unstack())
    print(y[['pl_name','kp','group','pl_orbeccen']].round(3).to_string(index=False))
    print(len(x),'spectra,',len(y),'orbits')
if __name__=='__main__':select()
