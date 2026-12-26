"""Equivalent projected area of the change in flux, allowing a steady floor."""
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c, k_B, m_e, e, R_sun

from forecast import HERE, datasets


def tb_constant(flux_mjy, ghz):
    """Brightness temperature times radius squared in K km² for a uniform disk."""
    x = (flux_mjy*u.mJy)*(16.28*u.pc)**2*c**2 / (2*np.pi*k_B*(ghz*u.GHz)**2)
    return x.to_value(u.K*u.km**2)


def resonance(ghz, n):
    return (2*np.pi*m_e*(ghz*u.GHz)/(n*e.si)).to_value(u.T)*1e4


def run():
    stars = pd.read_csv(HERE.parent/'energy/binary.csv')
    rows, models = [], []
    for name,_,low,high in datasets():
        delta = max(0.,low[0]-high[-1])
        for ghz in (2.,3.,4.):
            k = tb_constant(delta,ghz)
            r = np.sqrt(k/1e12)
            rows.append(dict(reduction=name,delta_mjy=delta,ghz=ghz,R_1e10_km=10*r,
                             R_1e11_km=r*np.sqrt(10),R_1e12_km=r,
                             Tb_Mdwarf=k/(.29*R_sun.to_value(u.km))**2))
            if ghz != 3:
                continue
            for s in stars.itertuples():
                wd = s.R_WD_km
                for polar in (4.19,5.28):
                    for harmonic in (1,2):
                        local = resonance(ghz,harmonic)
                        shell = wd*(1e6*polar/local)**(1/3)
                        models.append(dict(reduction=name,mass=s.mass,Tb_WD=k/wd**2,
                                           polar_MG=polar,n=harmonic,field_G=local,
                                           R_outer_km=shell,R_over_WD=shell/wd,
                                           fraction_lobe=shell/(s.RL_WD_over_a*
                                               s.separation_Rsun*R_sun.to_value(u.km)),
                                           fraction_area=(r/shell)**2,Tb_shell=k/shell**2))
    table = pd.DataFrame(rows)
    cases = pd.DataFrame(models)
    table.to_csv(HERE/'disks.csv',index=False,float_format='%.10g')
    cases.to_csv(HERE/'shells.csv',index=False,float_format='%.10g')
    print(table.to_string(index=False))
    print(cases[cases.reduction=='QL'].groupby('n')[
        ['Tb_WD','R_outer_km','R_over_WD','fraction_area','fraction_lobe','Tb_shell']
        ].agg(['min','max']).T)


if __name__ == '__main__':
    run()
