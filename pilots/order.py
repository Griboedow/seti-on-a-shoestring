"""Audit one-sided delay excesses against the exactly reversed order of colours."""
from pairs import np,pd,ROOT,verify,read,histogram,probability,sys,time,binom

def poisson():
    # Match the order of magnitude of the observed high-rate stream.
    rng=np.random.default_rng(591372)
    out=[]
    for rate in [10,100,500,1000]:
        total=np.zeros(1024,dtype=np.int64)
        for _ in range(10):
            n=1_000_000
            t=rng.exponential(1./rate,n).cumsum()
            pi=rng.choice([75,150],size=n,p=[.7,.3])
            det=10*rng.integers(0,7,n)
            total+=histogram(dict(pi=pi,t=t,det=det,gti=np.zeros(n,int)))[0]
        block,p=probability(total)
        odds=binom.sf(total[0]-1,total[0]+total[512],.5)
        step=3.*rate*.000008
        out.append(dict(hz=rate,events=10*n,hard_first=total[0],soft_first=total[512],
                        predicted_share=np.expm1(-step)/np.expm1(-step*64),actual_share=total[0]/block[0],
                        flat_tail=p[0],order_tail=odds))
    pd.DataFrame(out).to_csv(ROOT/'poisson.csv',index=False)
    print(pd.DataFrame(out).round(7).to_string(index=False),flush=True)

def get(split):
    d=pd.read_csv(ROOT/(split+'_files.csv'),dtype={'obsid':str})
    pred=pd.read_csv(ROOT/'forecasts.csv')
    records=[]
    curves=[]
    for x in pred.itertuples():
        group=d[(d.status=='ok')&(d.source==x.source)]
        t=np.zeros(1024,dtype=np.int64)
        for obs in group.obsid:t+=histogram(read(obs))[0]
        j=x.code
        q=j^512
        if split=='early':assert t[j]==x.hits
        value=binom.sf(t[j]-1,t[j]+t[q],.5)
        records.append(dict(name=x.name,source=x.source,period=split,code=j,hits=t[j],reverse=t[q],order_tail=value))
        if x.name in ('HR_1099','Sigma_Gem','IM_Peg','UX_Ari'):
            curves.extend(dict(name=x.name,period=split,delay_us=36+8*i,hard_first=t[i],soft_first=t[i+512])
                          for i in range(128))
    return records,curves

def run():
    verify()
    poisson()
    a,x=get('early')
    b,y=get('late')
    pd.DataFrame(x+y).to_csv(ROOT/'short_lags.csv',index=False)
    d=pd.DataFrame(a+b)
    d.to_csv(ROOT/'order.csv',index=False)
    print(d[d.period=='late'].nsmallest(6,'order_tail').to_string(index=False))
    verify()
if __name__=='__main__':
    if '--watch' in sys.argv:
        while not (ROOT/'validation.csv').exists():time.sleep(60)
    run()
