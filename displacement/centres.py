"""Transform the existing one-source fit, preserving reflection and detector scale."""
from pathlib import Path
import numpy as np,pandas as pd,sys,time
from astropy.io import fits
from astropy.wcs import WCS
from astropy import log
log.setLevel('WARNING')
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
ID='1005873614080407296'

def save(table,name):
    table.to_csv(ROOT/name,index=False,lineterminator='\n',float_format='%.14g')

def read(name):return pd.read_csv(ROOT/name,dtype={'id':str})
def files():
    a,b=[read(f'../{p}/photometry.csv') for p in ('colour','sodium')]
    q=pd.concat([a[a.id==ID],b],ignore_index=True)
    q=q[q.accepted&(q.det==6)&q.wave.between(4.45,4.98)].copy()
    keep=set(read('../sodium/comparison.csv').query('both').id)|{ID}
    q=q[q.id.isin(keep)].sort_values(['id','mjd']).reset_index(drop=True)
    q['red']=q.wave>4.8
    q['visit']=q.groupby('id').mjd.diff().gt(30).cumsum()
    assert len(keep)==32 and q.key.is_unique
    return q

def path(r):
    return ROOT.parent/('binary' if r.id==ID else 'sodium')/'scratch'/(r.key+'.fits')

def jacobian(h,x,y):
    w=WCS(h['IMAGE'].header,h).celestial
    points=w.all_pix2world([[x,y],[x+1.,y],[x,y+1.]],0)
    d=points[1:]-points[0]
    d[:,0]=(d[:,0]+180.)%360.-180.
    return d*[3600.*np.cos(np.deg2rad(points[0,1])),3600.]

def measure(q):
    output=[]
    for i,r in enumerate(q.itertuples()):
        with fits.open(path(r),memmap=False) as h:
            a=jacobian(h,r.x,r.y)
            assert abs(float(h['IMAGE'].header['MJD-AVG'])-r.mjd)<1.e-6
        s=np.sqrt(abs(np.linalg.det(a)))
        assert 5.<s<7.
        output.append(dict(key=r.key,xe=a[0,0],xn=a[0,1],ye=a[1,0],yn=a[1,1],pixel=s))
        if (i+1)%200==0:print(i+1,flush=True)
    return pd.DataFrame(output)

def add_sky(q):
    q=q.copy()
    q['east']=q.dx*q.xe+q.dy*q.ye
    q['north']=q.dx*q.xn+q.dy*q.yn
    q['sx']=q.dx*q.pixel
    q['sy']=q.dy*q.pixel
    return q

def visits(q):
    out=[]
    for (star,rel),group in q.groupby(['id','release']):
        red=int(group.red.sum())
        if min(red,len(group)-red)<3 or len(group)<7:continue
        for v,g in group.groupby('visit'):
            a,b=g[g.red],g[~g.red]
            if not len(a) or not len(b):continue
            columns=['east','north','sx','sy']
            diff=a[columns].median()-b[columns].median()
            u=g[['xe','xn']].to_numpy()/g.pixel.to_numpy()[:,None]
            angle=np.degrees(np.arctan2(*np.mean(u,axis=0)[::-1]))%360.
            out.append(dict(id=star,release=rel,visit=v,mjd=g.mjd.median(),red=len(a),
                  blue=len(b),angle=angle,**diff.to_dict()))
    return pd.DataFrame(out)

def score(x,y):
    a,b=np.linalg.norm(x),np.linalg.norm(y)
    return x@y/max(a,b) if max(a,b)>0 else 0.

def pair(v):
    sky=v[['east','north']].to_numpy()
    detector=v[['sx','sy']].to_numpy()
    return dict(sky=score(*sky),detector=score(*detector),east1=sky[0,0],
        north1=sky[0,1],east2=sky[1,0],north2=sky[1,1])

def combine(table):
    releases=[]
    rotations=[]
    for star,v in table.groupby('id'):
        z=v.groupby('release')[['east','north','sx','sy']].mean()
        if 'dr1' in z.index and 'qr3' in z.index:
            releases.append(dict(id=star,**pair(z.loc[['dr1','qr3']])))
        if len(v)<2:continue
        theta=v.angle.to_numpy()
        delta=abs((theta[:,None]-theta+180.)%360.-180.)
        i,j=np.unravel_index(delta.argmax(),delta.shape)
        if delta[i,j]>=120.:
            rotations.append(dict(id=star,angle=delta[i,j],visit1=v.visit.iloc[i],visit2=v.visit.iloc[j],
                                  **pair(v.iloc[[i,j]])))
    return pd.DataFrame(releases),pd.DataFrame(rotations)

def run():
    q=files()
    j=measure(q)
    save(j,'wcs.csv')
    v=visits(add_sky(q.merge(j,on='key',validate='one_to_one')))
    print(v[v.id==ID].round(5).to_string(index=False))
    save(v,'visits.csv')
    for tag,d in zip(['releases','opposed'],combine(v)):
        save(d,tag+'.csv')
        print(tag,len(d))
        if len(d) and ID in set(d.id):
            r=d[d.id==ID].iloc[0]
            print(r.to_dict())
            print('ranks',int((d.sky>=r.sky).sum()),int((d.detector>=r.detector).sum()))
if __name__=='__main__':run()
