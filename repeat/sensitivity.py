"""Known-location recovery on spectra of GJ 1214 excluded by the initial S/N cut."""
from one import *
import inject

def run():
    assert (ROOT/'result.json').is_file()
    p=planet()
    q=sequence()
    m,y=st.load(q)
    v,rel,sig=st.orbit(p,m)
    loc,amp=inject.proposals(12146764)
    assert np.min(np.abs(loc-J))>50
    idx=np.rint(loc).astype(int)
    z,g,_=st.reduce_spectra(y)
    clean=st.correlate(z,g,rel,sig)
    baseline,_=st.curve(clean,v)
    del clean,z,g
    y=inject.inject(y,loc,amp,v,rel,sig)
    z,g,_=st.reduce_spectra(y)
    f=st.correlate(z,g,rel,sig)
    del y,z,g
    per=st.shift_rows(f,v,idx)
    score,n=st.combine(per)
    a,b=[st.combine(x)[0] for x in np.split(per,[len(v)//2])]
    reverse,star,earth=[st.combine(st.shift_rows(f,t,idx))[0] for t in (-v,v*0,m.berv.values)]
    wave=np.array([st.p_rate(baseline,x) for x in score])
    shuffled=np.ones(len(idx))
    for k in range(0,len(idx),4):
        for j,h in enumerate(st.controls(f,v,idx[k:k+4])):
            if np.isfinite(h).sum()>=10000:shuffled[k+j]=st.p_upper(h,score[k+j])
    passed=((n>=.7*len(v))&(a>0)&(b>0)&(wave<.01)&(shuffled<.01)&(score>star)&(score>earth)&(score>reverse))
    result=pd.DataFrame(dict(position=loc,peak=amp,nearest=idx,used=n,score=score,first=a,last=b,
         reverse=reverse,star=star,earth=earth,p_wave=wave,p_shuffle=shuffled,passes=passed))
    result.to_csv(ROOT/'injections.csv',index=False,lineterminator='\n')
    print(result.groupby('peak').agg(n=('nearest','size'),score=('score','median'),passed=('passes','sum')).to_string())

if __name__=='__main__':run()
