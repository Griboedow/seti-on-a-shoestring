"""Account for every selected peak and its geometric overlap in each data split."""
from recover import Challenge, ROOT, BATCHES, ON, TABLE, parameters, predict, times, np, pd

def compare(ex,selected):
    params=parameters()[selected.orbit]
    values={}
    for split in ['fit','third','june']:
        results=[]
        for r in TABLE[ON&(TABLE.split==split)].itertuples():
            pred=predict(params,times(r))*selected.frequency_hz.to_numpy()[:,None,None]
            actual=ex.ratios[r.key]*ex.freq[:,None,None]
            fa=actual[:,:,1]
            fp=pred[:,:,1]
            wa=np.maximum(abs(actual[:,:,2]-actual[:,:,0]),abs(r.foff)*1.e6)
            wp=np.maximum(abs(pred[:,:,2]-pred[:,:,0]),abs(r.foff)*1.e6)
            lo=np.maximum((fa-wa/2)[:,None,:],(fp-wp/2)[None,:,:])
            hi=np.minimum((fa+wa/2)[:,None,:],(fp+wp/2)[None,:,:])
            results.append(np.maximum(hi-lo,0.)/wa[:,None,:])
        values[split]=np.concatenate(results,axis=2).mean(axis=-1)
    assert np.allclose(ex.associate(selected),values['fit'],atol=1.e-7)
    return values

def run():
    data=pd.read_csv(ROOT/'recovery.csv')
    assert len(data)==BATCHES*3*5 and data.recovered.sum()==72
    records=[]
    for i in range(BATCHES):
        ex=Challenge(i)
        tab=pd.read_csv(ex.root/'predictions.csv')
        for mode,group in tab.groupby('mode'):
            group=group.sort_values('choice').reset_index(drop=True)
            out=compare(ex,group)
            tests={s:pd.read_csv(ex.root/mode/(s+'_scores.csv')) for s in ['third','june']}
            for k,rec in enumerate(group.itertuples()):
                j=np.argmax(out['fit'][:,k])
                if out['fit'][j,k]==0:j=np.argmin(abs(ex.freq-rec.frequency_hz))
                a,b=[tests[s].iloc[k] for s in ('third','june')]
                assert a.choice==b.choice==rec.choice
                assert int(a.orbit)==int(b.orbit)==rec.orbit
                records.append(dict(batch=i,mode=mode,choice=rec.choice,orbit=rec.orbit,
                     frequency_hz=rec.frequency_hz,score=rec.score,closest_injected_hz=ex.freq[j],
                     amplitude=ex.power[j],fit_overlap=out['fit'][j,k],third_overlap=out['third'][j,k],
                     june_overlap=out['june'][j,k],matched=out['fit'][j,k]>=.5,
                     third_pass=a.passes,june_pass=b.passes,both=a.passes and b.passes))
            for j,f in enumerate(ex.freq):
                row=data[(data.batch==i)&(data['mode']==mode)&(data.amplitude==ex.power[j])].iloc[0]
                assert abs(row.best_overlap-out['fit'][j].max())<1.e-6
    d=pd.DataFrame(records)
    d.to_csv(ROOT/'challenge_peaks.csv',index=False,float_format='%.15g')
    print(d.groupby(['mode','matched'])[['third_pass','june_pass','both']].sum())
    print(d[d.matched].groupby('both')[['fit_overlap','third_overlap','june_overlap']].median())
    print(d[d.matched & ~d.both][['batch','amplitude','fit_overlap','third_overlap','june_overlap']])
    print(d[(~d.matched)&d.both].round(4).to_string(index=False))
    s=data.groupby(['mode','amplitude']).agg(trials=('batch','size'),selected=('matched','sum'),
           third=('third','sum'),june=('june','sum'),both=('recovered','sum')).reset_index()
    s.to_csv(ROOT/'challenge_counts.csv',index=False)

if __name__=='__main__':run()
