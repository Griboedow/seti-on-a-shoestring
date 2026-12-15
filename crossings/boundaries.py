"""Use only centres whose entire averaging window was observed in both passages."""
from score import np,pd,ROOT,load,verify,interp,save,DISC,GRID

def complete(a,b):
    def windows(y):return np.lib.stride_tricks.sliding_window_view(y,11,axis=-1)
    window=windows(np.stack((a,b)))
    good=np.isfinite(window).all(axis=(0,1,3))
    use=window[:,:,good,:]
    if good.sum()<40:return good.sum(),np.full(2,np.nan)
    residual=use[:,:,:,5]-use.mean(-1)
    cap=4.*np.mean(abs(residual),axis=-1,keepdims=True)
    y=np.clip(residual,-cap,cap)
    y-=y.mean(axis=-1,keepdims=True)
    scale=np.linalg.norm(y,axis=-1,keepdims=True)
    y/=np.where(scale>0,scale,np.nan)
    return int(good.sum()),(y[0]*y[1]).sum(-1)

def run():
    verify(True)
    rows=[]
    for r in pd.read_csv(ROOT/'predictions.csv').itertuples():
        a,b=[load(r,k,False) for k in '12']
        for name,grid in [('approach',DISC),('departure',GRID)]:
            n,coef=complete(interp(a,grid),interp(b,grid))
            rows.append(dict(tic=r.tic,half=name,n=n,sap=coef[0],pdc=coef[1],score=coef.min()))
    table=pd.DataFrame(rows)
    save(table,'interior.csv')
    s=table.pivot(index='tic',columns='half',values='score')
    print(s.round(4).to_string())
    print('Both >=.45',int((s.min(axis=1,skipna=False)>=.45).sum()))
if __name__=='__main__':run()
