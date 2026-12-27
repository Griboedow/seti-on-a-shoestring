"""Rebuild the within-visit covariance using the original W2 cuts."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
OLD = PROJECT/'five/remnant'
sys.path.insert(0, str(PROJECT/'floor'))
import measure
import match


def main():
    # The original extraction verifies the downloads, catalog and query keys.
    measure.SCR = measure.ROOT = OLD/'scratch'
    scans = match.assign(measure.data(folder=measure.ROOT))
    ids = pd.read_csv(OLD/'cells_2.csv').star
    chosen = pd.read_csv(OLD/'coefficients.csv.gz').query('order==2 and star in @ids')
    keys = ['star','visit']
    z = scans.merge(chosen[keys], on=keys, validate='many_to_one')
    rows, split = [], []
    for (star,v), block in z.groupby(keys):
        phi = (block.phase.to_numpy()-measure.A.combined_W2)*(2*np.pi)
        a = np.column_stack([np.ones(len(phi)),np.cos(phi),np.sin(phi),
                             np.cos(2*phi),np.sin(2*phi)])
        w = np.sqrt(block.w.to_numpy())
        design = a*w[:,None]
        assert np.linalg.cond(design)<=10
        b = np.linalg.lstsq(design,block.y.to_numpy()*w,rcond=None)[0]
        cov = np.linalg.inv(design.T@design)
        # Refit a changing mean plus signed cosine in scan space.
        extra = .01*b[0]*(1+np.cos(phi))
        trial = np.linalg.lstsq(design,(block.y.to_numpy()+extra)*w,rcond=None)[0]
        np.testing.assert_allclose((trial-b)/b[0],[.01,.01,0,0,0],atol=1e-12)
        rows.append((int(star),int(v),block.mjd.mean(),*b[:3],*cov.diagonal()[:3],
                     cov[0,1],cov[0,2]))
        # Phase ordering is fixed by the orbit and does not use the fluxes.
        if len(phi)>=12:
            order = np.argsort(phi%(2*np.pi))
            parts = (order[::2],order[1::2])
            if all(np.linalg.cond(design[j])<=10 for j in parts):
                both = [np.linalg.lstsq(design[j],(block.y.to_numpy()*w)[j],
                                        rcond=None)[0][:3] for j in parts]
                split.append([int(star),int(v),len(phi),*both[0],*both[1]])
    halves = pd.DataFrame(split,columns=keys+['scans','MA','CA','SA','MB','CB','SB'])
    halves.to_csv(HERE/'halves.csv.gz',index=False,float_format='%.12g',
                  compression={'method':'gzip','mtime':0})
    print('Split fits',len(halves),'target',sum(halves.star==0))
    out = pd.DataFrame(rows,columns=keys+['mjd','M','C','S','vM','vC','vS','covC','covS'])
    original = chosen.set_index(keys).loc[pd.MultiIndex.from_frame(out[keys])]
    assert len(out)==len(chosen)
    np.testing.assert_allclose(out.M,original['mean'],rtol=1e-10)
    np.testing.assert_allclose(out.C/out.M,original.cosine,atol=1e-11)
    np.testing.assert_allclose(out.S/out.M,original.sine,atol=1e-11)
    out.to_csv(HERE/'visits.csv.gz',index=False,float_format='%.13g',
               compression={'method':'gzip','mtime':0})
    print(len(out),'verified two-harmonic fits for',len(ids),'stars')


if __name__=='__main__':
    main()
