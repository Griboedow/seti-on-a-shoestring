"""How much would a real, stationary AllWISE neighbour affect the inferred loss?"""
from retrieve import ROOT,np,pd,save,R,D

def light(mjd):
    a,d=91.379098,60.819429
    dt=(mjd-57388.5)/365.25
    sep=np.hypot((a-R)*3600*np.cos(np.radians(D))-.290189*dt,(d-D)*3600+.788782*dt)
    sigma=6.4/2.35482
    flux=171787.*10**(-.4*12.31)
    return sep,flux*np.exp(-.25*(sep/sigma)**2)

def run():
    target=pd.read_csv(ROOT/'fits.csv').query('star==0').set_index('visit')
    visits=pd.read_csv(ROOT/'visits.csv')
    rows=[]
    for j in (0,1):
        a=target.loc[j]
        v=visits[visits.early==j].copy()
        radius,x=light(a.mjd)
        dist,y=light(v.mjd)
        full=171787.*10**(-.4*12.31)
        for key,b,c in [('none',0.,0.),('gaussian',x,y),('full_late',0.,full)]:
            loss=(a['mean']-b)-((v.raw-c)/v.scale).median()
            rows.append(dict(early=j,model=key,sep_first=radius,closest=dist.min(),
                  subtracted_early=b,subtracted_late=np.median(c),loss=loss,ratio=loss/a.amp))
    d=pd.DataFrame(rows)
    print(d.round(3).to_string(index=False))
    save(d,'neighbour.csv')

if __name__=='__main__': run()
