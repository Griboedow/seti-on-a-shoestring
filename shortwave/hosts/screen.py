"""Leave-one-out baselines for a two-band search around nearby stars."""
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from select_stars import stars,ROOT

def build():
    d,ref,flow=stars()
    gaia=pd.read_csv(ROOT/'gaia.csv')
    w=pd.read_csv(ROOT/'allwise.csv',dtype={'cc_flags':str,'var_flg':str,'moon_lev':str})
    w['other_10']=w.groupby('id').offset.transform(lambda x:(x<10).sum())-1
    d=d.merge(gaia,on='id',validate='one_to_one').merge(w.drop_duplicates('id'),on='id',how='left')
    d['old_mir']=d.W3mag.notna()&d.W4mag.notna()
    for band in [3,4]:
        for prefix,key in [('',f'w{band}mpro'),('e_',f'w{band}sigmpro')]:
            d[f'{prefix}W{band}mag']=d[key]
    d['good_rv']=d.radial_velocity.notna()&(d.radial_velocity_error<=5)
    d['v3d']=np.hypot(d.vt,d.radial_velocity)
    d['matched']=d.offset<2.5
    d['quality']=(d.cc_flags.str[2:]=='00')&(d.ext_flg==0)&(d.w3rchi2<2.5)&(d.w4rchi2<2.5)&(d.nb==1)&(d.other_10==0)
    d['single']=(d.non_single_star==0)
    d['detected']=d.matched&(d.w3snr>=10)&(d.w4snr>=5)&(d.w3sat==0)&(d.w4sat==0)
    d['clean']=d.detected&d.quality&d.single&d.good_rv
    d['eligible']=d.detected&d.quality&d.single
    ref['eligible']=ref.e_W3mag.between(.001,.108)&ref.e_W4mag.between(.001,.217)&(ref.W3mag>=3.8)
    pool=pd.concat([d[d.eligible],ref[ref.eligible]],ignore_index=True)
    return d,pool

def features(t):
    return np.column_stack([t.bp_rp/.12,t.Ksmag/1.,t.lat.abs()/75,t.beta.abs()/60,t.dG/.8])

def score(d,pool,k=48):
    d=d.copy()
    _,raw=cKDTree(features(pool)).query(features(d),k=k+1)
    idx=np.stack([a[pool.id.to_numpy()[a]!=b][:k] for a,b in zip(raw,d.id)])
    c=pool.bp_rp.to_numpy()[idx]-d.bp_rp.to_numpy()[:,None]
    dm=pool.Ksmag.to_numpy()[idx]-d.Ksmag.to_numpy()[:,None]
    d['support']=np.sum((np.abs(c)<=.3)&(np.abs(dm)<=1.5),axis=1)
    d['color_shift']=np.median(c,axis=1)
    for band in [3,4]:
        mag=f'W{band}mag'
        y=(pool.Ksmag-pool[mag]).to_numpy()[idx]
        # A local slope reduces bias towards the dense blue end of the sequence.
        center=np.median(y,axis=1)[:,None]
        z=np.clip(y-center,-.18,.18)
        dx=c-c.mean(axis=1)[:,None]
        slope=np.sum(dx*z,axis=1)/(np.sum(dx*dx,axis=1)+.002)
        corrected=y-c*slope[:,None]
        expected=np.median(corrected,axis=1)
        scatter=1.4826*np.median(np.abs(corrected-expected[:,None]),axis=1)
        error=np.sqrt(d.e_Ksmag**2+d['e_'+mag]**2+.025**2)
        d[f'delta{band}']=d.Ksmag-d[mag]-expected
        d[f'scale{band}']=np.maximum(scatter,error)
        d[f'z{band}']=d[f'delta{band}']/d[f'scale{band}']
    d['joint_score']=np.minimum(d.z3,d.z4)
    d['excess']=(d.delta3>=.15)&(d.delta4>=.25)&(d.joint_score>=3)
    d['inverse']=(d.delta3<=-.15)&(d.delta4<=-.25)&(d.z3<=-3)&(d.z4<=-3)
    d['supported']=d.support>=k//2
    return d

def run():
    d,pool=build()
    ref=pool[~pool.near]
    x=score(d,pool)
    x['primary']=x.clean&x.supported
    for k in [24,96]:
        t=score(d,pool,k)
        for key in ['delta3','delta4','joint_score','support','excess']:
            x[f'{key}_{k}']=t[key]
    v=score(ref,pool)
    v=v[v.supported]
    summary={'field_comparisons':len(v),'field_excess':int(v.excess.sum()),
             'field_negative':int(v.inverse.sum()),'pool':len(pool)}
    for name,p in [('all',x),('matched',x[x.matched]),('detected',x[x.detected]),
                   ('no_rv_cut',x[x.eligible&x.supported]),('primary',x[x.primary])]:
        pdet=p[p.detected]
        summary[name]=dict(n=len(p),old_wise=int(p.old_mir.sum()),quality=int(p.quality.sum()),
            rv=int(p.good_rv.sum()),excess=int(pdet.excess.sum()),inverse=int(pdet.inverse.sum()),
            w3_alone=int(((pdet.delta3>=.15)&(pdet.z3>=3)).sum()),
            w4_alone=int(((pdet.delta4>=.25)&(pdet.z4>=3)).sum()))
    p=x[x.primary]
    summary['common_excess_recovery']={str(c):float(((p.delta3+c>=.15)&(p.delta4+c>=.25)&
        (p.delta3+c>=3*p.scale3)&(p.delta4+c>=3*p.scale4)).mean()) for c in [.15,.20,.30,.50]}
    summary['alternate_counts']={str(k):int(p[f'excess_{k}'].sum()) for k in [24,96]}
    x=x.sort_values('joint_score',ascending=False)
    x.to_csv(ROOT/'scores.csv',index=False,float_format='%.11g')
    v[['id','bp_rp','Ksmag','dG','delta3','delta4','z3','z4','excess','inverse']].to_csv(
        ROOT/'field.csv.gz',index=False,float_format='%.7g',compression={'method':'gzip','mtime':0})
    print(json.dumps(summary,indent=2))
    (ROOT/'counts.json').write_text(json.dumps(summary,indent=2)+'\n')
    cols='id designation dist bp_rp Ksmag dG delta3 delta4 z3 z4 support ccf w3rchi2 w4rchi2 ext_flg good_rv primary'.replace('ccf','cc_flags').split()
    print(x[x.detected][cols].head(12).round(3).to_string(index=False))
    print(x[x.primary].nlargest(5,'z4')[cols].round(3).to_string(index=False))

if __name__=='__main__':
    run()
