"""Apply the model chosen without dip amplitudes and compare common exposures."""
from train import *
from smear_rejection import joint_projection

def slow(t,off,y,T):
    # Half-day medians independent of known events and their buffers.
    df = pd.DataFrame(dict(bin=np.floor((t-t.min())*2),wing=y,direct=T))
    df = df[off].groupby('bin').agg({'direct':['count','median'],'wing':['median']})
    a = df.loc[df.direct['count']>=10]
    v,w = a.direct['median'].to_numpy(),a.wing['median'].to_numpy()
    return len(a),np.corrcoef(v,w)[0,1],np.polyfit(v,w,1)[0],m.mad(w-v)*1.e6

def main():
    t,h,good,X,T,W,off,folds,Z = inputs()
    center = np.median(T[good])
    choice = json.loads((ROOT/'choice.json').read_text())
    models = dict(np.load(SCR/'models.npz'))
    report = pd.read_csv(ROOT/'calibration.csv')
    compare = list(dict.fromkeys([choice['best'],choice['external']]+report.drop_duplicates('family').model.tolist()))
    data = {'direct':T/center}
    q = W.sum(axis=(1,2))
    for model in compare:
        y = np.full(len(T),np.nan)
        y[good]=q[good]/np.exp(models[model])/center
        data[model]=y
    sums,slows = [],[]
    outputs = {}
    for model,y in data.items():
        info,tabs,inj,res = m.fit(model,y,1,h,good,X)
        sums.append(info)
        rows = np.flatnonzero(good&off)
        slows.append([model,*slow(t[rows],off[rows],y[rows],data['direct'][rows])])
        outputs[model] = res
        if model==choice['best']:
            tabs.to_csv(ROOT/'offsets.csv',index=False,float_format='%.10g')
            inj.to_csv(ROOT/'insertions.csv',index=False,float_format='%.10g')
            for side,sel in [('early',np.arange(len(t))<len(t)//2),('late',np.arange(len(t))>=len(t)//2)]:
                # Trim spline columns specific to the other half through rank-revealing QR.
                part = m.fit(side,y,1,h*sel,good&sel,X[sel[good]])[0]
                sums.append(part)
    metrics = pd.DataFrame(sums)
    metrics.to_csv(ROOT/'scores.csv',index=False,float_format='%.10g')
    print(metrics[['series','n','n_overlap','scale','scatter_at_zero','empirical_rank','hits_1']].round(5).to_string(index=False))
    slowtab = pd.DataFrame(slows,columns=['series','half_days','correlation','slope','scatter_ppm'])
    slowtab.to_csv(ROOT/'variability.csv',index=False,float_format='%.10g')
    print(slowtab.round(4).to_string(index=False))
    for name in ['direct',choice['best']]:
        assert np.isfinite(outputs[name]).sum()>0
    both = joint_projection(t,h,good,X,data,outputs,choice['best'],ROOT)
    print(both.to_string(index=False))
    np.savez_compressed(SCR/'series.npz',t=t,h=h,good=good,off=off,folds=folds,T=data['direct'],U=data[choice['best']],
                        direct_res=outputs['direct'],wing_res=outputs[choice['best']])

if __name__ == '__main__':
    main()
