"""Verify the recovery experiment and compute the response of the optical passbands."""
from search import *
from scipy.signal import find_peaks

def summarize():
    t=pd.read_csv(ROOT/'recovery.csv',dtype={'passed_q':str})
    assert len(t)==512 and not t.duplicated(['track','quarter','amplitude']).any()
    assert t.groupby('amplitude').size().eq(64).all()
    assert t.groupby(['track','quarter']).q_true.nunique().eq(1).all()
    extra=[]
    for r in t.itertuples():
        found=np.array([] if pd.isna(r.passed_q) else list(map(int,r.passed_q.split())))
        assert r.selected==(abs(r.offset_bins)<=3.)
        assert r.blind==bool((abs(found-r.q_true)<=3.).any())
        assert len(found)<=3
        order=np.arange(1,14)
        k=abs(found[:,None]-order*r.q_true)
        ordinal=order[np.argmin(k,axis=1)]
        offset=found-ordinal*r.q_true
        assert r.harmonic==bool(((abs(offset)<=3.)&(ordinal>1)).any())
        assert r.other==bool((abs(offset)>3.).any())
        assert r.known_passed==(r.known_minimum>0 and r.known_beats_controls and r.known_adjusted_48<=.05)
        for q,j,x in zip(found,ordinal,offset):
            if abs(x)<=3:continue
            extra.append(dict(track=r.track,planet=r.planet,model=r.model,amplitude=r.amplitude,
                  q_true=r.q_true,phase=r.phase_true,peak=int(q),order=j,offset=x,abs_bins=abs(x)))
    a=pd.DataFrame(extra)
    a.to_csv(ROOT/'sidebands.csv',index=False)
    assert len(a)==160 and a.abs_bins.between(115.5,117.5).sum()==106
    t['only_harmonic']=t.harmonic&~t.blind
    t['either']=t.blind|t.harmonic
    assert (t.either|~t.other).all()
    d=t.groupby('amplitude').agg(clocks=('track','size'),selected=('selected','sum'),known=('known_passed','sum'),
             blind=('blind','sum'),only_harmonic=('only_harmonic','sum'),either=('either','sum'),unrelated_peak=('other','sum'))
    d.to_csv(ROOT/'efficiency.csv')
    print(d.to_string())
    print('Blind misses with harmonics',t.only_harmonic.sum())

def response():
    # A translated narrow Fourier peak samples the transform of the two windows.
    # This compares geometry alone, with no stellar data, Doppler shift or whitening.
    z=[]
    for ix in GROUP:
        use=np.interp(WAVE[ix],st.WAVE,st.MASK.astype(float))>.999
        win=np.zeros(M)
        win[REL[ix[use]].astype(int)]=1.
        z.append(rfft(win)[:1025]/win.sum())
    z=np.array(z)
    p=project(z,np.angle(z.sum(axis=0)))
    d=(np.arange(z.shape[1])*1000./M)
    s=p.min(axis=0)
    peaks=find_peaks(s)[0]
    peaks=peaks[d[peaks]>=.1]
    sel=peaks[np.argsort(-s[peaks])]
    a=pd.DataFrame(dict(bin=np.arange(len(d)),separation_ps=d,blue=p[0],red=p[1],minimum=s))
    print(a.iloc[sel[:4]].to_string(index=False))
    assert sel[0]==116 and sel[1]==144
    a.to_csv(ROOT/'window.csv',index=False)
if __name__=='__main__':
    summarize()
    response()
