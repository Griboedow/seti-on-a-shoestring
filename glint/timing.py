"""Check sequence timing, wavelength registration and simultaneous space photometry."""
from reflection import GROUPS,CENTER,ROOT,SCR,WAVE,IX,plan,trails,align,load,smooth,np,pd,json
from geometry import P,T,rays
from photometry import sector,FIELDS,wide,rank

def run():
    data=[]
    for group in GROUPS:
        d,folder=plan(group)
        d['group']=group
        m=pd.read_csv(ROOT/f'{group}_epochs.csv').set_index('dp_id')
        for r in d.itertuples():
            y=m.loc[r.dp_id]
            if y.weight<=0:continue
            t=np.array(json.loads(r.sub_bjd)) if group=='ESPRESSO' else np.array([r.bjd])
            dt=r.exptime/len(t)/86400.
            mid=t[:,None]+dt*((np.arange(100)+.5)/100.-.5)
            w,v,_=rays(CENTER,(mid-2457000.-T)/P)
            x=dict(group=group,dp_id=r.dp_id,used=y.used,bjd=r.bjd,n=len(t),
                   planned_weight=y.weight,individual_weight=w.mean(),
                   product_rv=y.kms,individual_rv=np.sum(w*v)/w.sum() if w.sum()>0 else np.nan,
                   sector=0,cadences=0,overlap_minutes=0.)
            files=pd.read_csv(ROOT/'early_files.csv')
            win=files[(files.start<r.bjd-2457000.)&(files.end>r.bjd-2457000.)]
            if len(win):
                k=int(win.sector.iloc[0])
                t0,flux=sector(k)
                lo=(t0-1./1440.)[:,None]
                hi=(t0+1./1440.)[:,None]
                a=t[None,:]-2457000.
                length=np.maximum(0.,np.minimum(hi,a+dt/2)-np.maximum(lo,a-dt/2)).sum(axis=1)
                x.update(sector=k,cadences=int(np.sum(length>0)),overlap_minutes=length.sum()*1440.)
                center=T+P*(np.rint((r.bjd-2457000.-T)/P-CENTER)+CENTER)
                side=(abs(t0-center)>=.018*P)&(abs(t0-center)<=.038*P)
                for i,key in enumerate(FIELDS):
                    if length.sum()>0 and side.sum()>8:
                        c=np.polyfit((t0-center)[side],flux[side,i],1)
                        adjusted=flux[:,i]-np.polyval(c,t0-center)
                        x[key]=np.average(adjusted[length>0],weights=length[length>0])
            data.append(x)
    a=pd.DataFrame(data)
    a.to_csv(ROOT/'timing.csv',index=False,float_format='%.15g')
    print(a[['group','used','planned_weight','individual_weight','product_rv','individual_rv','sector','cadences','overlap_minutes']].round(4).to_string(index=False))
    # Compare one nearby-in-time spectrum from each instrument on their shared wavelength grid.
    h,hd=plan('HARPS2')
    e,ed=plan('ESPRESSO')
    t0=2458424.85
    h=h.iloc[[np.argmin(abs(h.bjd-t0))]]
    e=e.iloc[[np.argmin(abs(e.bjd-t0))]]
    h0=load(h.reset_index(),hd)[0].astype(float)
    e0=load(e.reset_index(),ed)[0].astype(float)
    template=h0/smooth(h0)-1.
    aligned,s=align(e0,template)
    corr=float(np.corrcoef(template[IX],aligned[IX])[0,1])
    controls=[]
    for split in ['early','late']:
        g=pd.read_csv(ROOT/f'{split}_sectors.csv')
        j=int(pd.read_csv(ROOT/'prediction.csv').j.iloc[0])
        for k in FIELDS:
            z=wide(g,k+'_z')
            controls.append(dict(split=split,field=k,n=int(np.isfinite(z[:,j]).sum()),
                positive=int(np.sum(z[:,j]>0)),median=np.nanmedian(wide(g,k)[:,j]),
                upper=rank(z,j),lower=rank(-z,j)))
    pd.DataFrame(controls).to_csv(ROOT/'detector.csv',index=False,float_format='%.10g')
    check=dict(harps=h.dp_id.iloc[0],espresso=e.dp_id.iloc[0],shift_kms=float(s),correlation=corr)
    print(check)
    (ROOT/'registration.json').write_text(json.dumps(check,indent=2))
    assert abs(s)<1 and corr>.93 and np.sum(a.used)==8
if __name__=='__main__':run()
