"""Compare spatial residuals with a brightness change and a common pointing shift."""
import numpy as np
import pandas as pd
import warnings
from numpy.lib.stride_tricks import sliding_window_view
from archive import ROOT,CACHE,load
from metadata import cached


def series(d,m):
    half=9+m//2
    cad=d['cad']
    ok=(d['flag']==0)&np.isfinite(d['cx']+d['cy'])
    whole=sliding_window_view(ok,m+18).all(axis=1)&(cad[2*half:]-cad[:-2*half]==2*half)
    out={}
    for k in ('cx','cy'):
        w=sliding_window_view(d[k],m+18)
        baseline=.5*(w[:,:8].mean(axis=1)+w[:,-8:].mean(axis=1))
        out[k]=w[:,9:9+m].mean(axis=1)-baseline
    return pd.DataFrame(out,index=cad[half:-half])[whole]


def spatial(p):
    quiet=p.pivot(index='y',columns='x',values='quiet').to_numpy()
    diff=p.pivot(index='y',columns='x',values='delta').to_numpy()
    aperture=p.pivot(index='y',columns='x',values='aperture').to_numpy()
    # The first-order residual of an image shifted by d is -d dot grad(image).
    dy,dx=np.gradient(quiet)
    good=np.isfinite(quiet+diff+dx+dy)
    y=diff[good]
    flux=(quiet*aperture)[good]
    shift=np.column_stack((-dx[good],-dy[good]))
    def regress(M):
        a=np.linalg.lstsq(M,y,rcond=None)[0]
        return 1-np.sum((M@a-y)**2)/np.sum(y**2),a
    val,cf=regress(flux[:,None])
    vshift,b=regress(shift)
    combined,_=regress(np.column_stack([flux,shift]))
    return dict(flux_fraction_explained=val,shift_fraction_explained=vshift,
                joint_fraction_explained=combined,shift_fit_dx=b[0],shift_fit_dy=b[1])


def main():
    dump=cached('dumps.csv','https://tess.mit.edu/public/files/Table_of_momentum_dumps.csv')
    tab=pd.read_csv(dump,comment='#',header=None)
    dump_cad=tab.iloc[:,3].to_numpy(dtype=float)
    events=pd.read_csv(ROOT/'vetting.csv')
    friends=pd.read_csv(ROOT/'neighbors.csv')
    images=pd.read_csv(ROOT/'pixel_differences.csv')
    rows=[]
    for r in events.itertuples():
        p=images[(images.TICID==r.TICID)&(images.sector==r.sector)]
        rec=spatial(p)
        voters=friends[(friends.target==r.TICID)&(friends.sector==r.sector)]
        tracks=[]
        for t in voters.comparison:
            d=load(t,r.sector)
            tracks.append(series(d,r.m))
        long=pd.concat(tracks)
        bycad=long.groupby(level=0)
        star=bycad.median()
        star=star[bycad.size()>=max(4,len(voters)-2)]
        amp=np.hypot(star.cx,star.cy)
        val=star.loc[r.cadence].to_numpy()
        shifts=long.loc[r.cadence].to_numpy()
        pred=[rec['shift_fit_dx'],rec['shift_fit_dy']]
        cosine=np.dot(val,pred)/(np.linalg.norm(val)*np.linalg.norm(pred))
        rows.append(dict(TICID=r.TICID,sector=r.sector,**rec,neighbor_dx=val[0],neighbor_dy=val[1],
                         shift_direction_cosine=cosine,n_neighbors=len(shifts),
                         n_same_half_plane=int((shifts@val>0).sum()),n_field_epochs=len(amp),
                         fraction_field_shifts_at_least_as_large=float((amp>=amp.loc[r.cadence]).mean()),
                         minutes_to_nearest_listed_dump=2*np.min(abs(dump_cad-r.cadence))))
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'pointing.csv',index=False,float_format='%.10g')
    print(out.round(5).to_string(index=False))


if __name__=='__main__':main()
