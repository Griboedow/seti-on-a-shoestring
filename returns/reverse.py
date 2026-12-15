"""Identify the single direction in the reversed-Doppler control."""
from match import *

def main():
    s=Survey()
    found=[]
    for r in s.pairs.itertuples():
        i,j=r.early,r.late
        a,b=s.visits.loc[i],s.visits.loc[j]
        f=select(s.hits(i),'outside_suppression')
        g=select(s.hits(j),'outside_suppression')
        if not len(f) or not len(g):continue
        for line in f.itertuples():
            q=predict(line.hz,b,a)
            for hit in g[abs(g.hz-q)<=15].itertuples():
                rr=dict(star=r.star,early=i,late=j,first=line.row,second=hit.row,
                    first_hz=line.hz,second_hz=hit.hz,reverse_offset=hit.hz-q,
                    expected_offset=hit.hz-predict(line.hz,a,b),first_rate=line.drift,
                    second_rate=hit.drift,first_snr=line.snr,second_snr=hit.snr)
                for k,x in [('first',line.hz),('second',hit.hz)]:
                    idx=np.unique(np.searchsorted(s.E,np.flatnonzero(abs(s.freq-x)<=5000),side='right'))
                    rr[k+'_other_names_5khz']=s.m.loc[idx].name[s.m.loc[idx].name!=r.star].nunique()
                found.append(rr)
    z=pd.DataFrame(found)
    assert z.star.nunique()==1
    print(z.round(4).to_string(index=False))
    z.to_csv(ROOT/'reverse.csv',index=False,float_format='%.13g')
if __name__=='__main__':main()
