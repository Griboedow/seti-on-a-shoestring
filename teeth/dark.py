"""Carry one simultaneous laser phase across each closely spaced pair at HD 75289."""
from leakage import *

def run():
    t=pd.read_csv(ROOT/'leakage.csv')
    rows=[]
    for i in [0,2,4,6,8]:
        prior=t[(t.file==URLS[i])&(t.frame=='local')&(t.setting=='current')].iloc[0]
        k=int(prior.q-Q[0])
        for j in [i,i+1]:
            f,m=obtain(j,URLS[j])
            w,a,v=f['A']
            z,g=stacked([(np.stack(list(transforms(w,a))),v)])
            u=project(z,prior.fixed_phase)
            blue,red=u[:,k]
            if j==i:
                np.testing.assert_allclose([blue,red],[prior.blue,prior.red],atol=1.e-6)
            rows.append(dict(pair=i//2+1,file=URLS[j],first=i==j,spacing_GHz=prior.spacing_GHz,
                q=prior.q,phase=prior.fixed_phase,blue=blue,red=red,
                modulus_blue=abs(z[0,k]),modulus_red=abs(z[1,k]),
                phase_blue=np.angle(z[0,k]),phase_red=np.angle(z[1,k])))
    d=pd.DataFrame(rows)
    print(d[['pair','first','blue','red','modulus_blue','modulus_red']].round(3).to_string(index=False))
    d.to_csv(ROOT/'dark.csv',index=False)
if __name__=='__main__':run()
