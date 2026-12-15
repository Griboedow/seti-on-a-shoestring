"""Screen resolved nearby binaries, with a separate stellar locus and matched shuffles."""
import json
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from fetch import load,ROOT

def subset(stars,pairs):
    s=stars.set_index('GaiaEDR3').copy()
    coordinates=SkyCoord(s.RA_ICRS,s.DE_ICRS,unit='deg')
    s['lat']=coordinates.galactic.b.deg
    s['beta']=coordinates.barycentrictrueecliptic.lat.deg
    s['c']=s.BPmag-s.RPmag
    s['vt']=4.74047*np.hypot(s.pmRA,s.pmDE)/s.Plx
    s['distance']=1000/s.Plx
    s['MG']=s.Gmag+5*np.log10(s.Plx)-10
    s['MK']=s.Ksmag+5*np.log10(s.Plx)-10
    s['KW3']=s.Ksmag-s.W3mag
    s['KW4']=s.Ksmag-s.W4mag
    s['W23']=s.W2mag-s.W3mag
    s['JK']=s.Jmag-s.Ksmag
    s['GK']=s.Gmag-s.Ksmag
    ids=pd.concat([pairs.SourceID1,pairs.SourceID2]).value_counts()
    s['field']=~s.index.isin(ids.index)
    s['unique']=s.index.isin(ids.index[ids==1])
    s['astrometry']=(s.RUWE<1.3)&(s.IPDfmp<=1)&(s.WDprob<.1)&(s.GCNSprob>.9)
    s['optical']=(s.RFBP>25)&(s.RFRP>25)&(s.RFG>100)&s.c.between(.45,3.8)&s['E(BP/RP)'].between(1+.015*s.c**2,1.3+.06*s.c**2)
    s['near']=(s.Plx>=10)&(s.Plx/s.e_Plx>=20)
    s['sky']=s.lat.abs()>=15
    s['nir']=s.Ksmag.between(4.5,11)&s.e_Ksmag.between(.001,.06)
    s['mir']=s.W3mag.between(4,13)&s.e_W3mag.between(.001,.12)
    # Estimate the main sequence from non-pair stars independently of W3.
    ms=s.loc[s.field&s.near&s.sky&s.astrometry&s.optical&s.nir]
    centres=np.arange(.45,3.81,.025)
    def locus(col):
        y=np.array([ms.loc[np.abs(ms.c-x)<.04,col].median() for x in centres])
        return np.interp(s.c,centres,y)
    s['dG']=s.MG-locus('MG')
    s['dK']=s.MK-locus('MK')
    s['dwarf']=s.dG.between(-.5,1.25)
    s['primary']=s.near&s.sky&s.astrometry&s.optical&s.nir&s.mir&s.dwarf
    # Broader diagnostic pool retains potentially confused and low-latitude systems.
    s['audit']=s.near&s.optical&s.nir&s.mir&(s.WDprob<.1)&s.dG.between(-1.25,1.5)
    q=pairs.copy()
    counts={'catalogue_rows':len(q)}
    for label,cut in [('bound_binary',(q.bound==1)&(q.binary==1)&(q.Coma==0)&(q.Hyades==0)),
                      ('geometry',(q.projSep<=20000)&(q.Sep>=20))]:
        q=q.loc[cut.reindex(q.index)]
        counts[label]=len(q)
    auditing=q[q.SourceID1.isin(s.index[s.audit])&q.SourceID2.isin(s.index[s.audit])].copy()
    for label in ['unique','near','sky','astrometry','optical','nir','mir','dwarf']:
        q=q[q.SourceID1.isin(s.index[s[label]])&q.SourceID2.isin(s.index[s[label]])]
        counts[label]=len(q)
    # Exclude two optical positions associated with the same infrared record.
    def distinct(df):
        l=s.loc[df.SourceID1]
        r=s.loc[df.SourceID2]
        return ((l['2MASS'].fillna('-').to_numpy()!=r['2MASS'].fillna('-').to_numpy()) &
                ((l.WISE.fillna('-').to_numpy()!=r.WISE.fillna('-').to_numpy()) | l.WISE.isna().to_numpy() | r.WISE.isna().to_numpy()))
    q=q.loc[distinct(q)]
    counts['distinct']=len(q)
    auditing['primary']=auditing.index.isin(q.index)
    assert set(q.index)==set(auditing.index[auditing.primary])
    counts['audit_pairs']=len(auditing)
    ids=np.unique(auditing[['SourceID1','SourceID2']].to_numpy())
    base=s.loc[s.field&s.primary].sort_index().copy()
    holdout=np.random.default_rng(9541).uniform(size=len(base))<.2
    train=base.loc[~holdout]
    valid=base.loc[holdout]
    counts['train']=len(train)
    counts['validation']=len(valid)
    return s.loc[ids].copy(),auditing,train,valid,counts

def features(s):
    return np.column_stack((s.c/.07,s.Ksmag/.7,s.lat.abs()/35,s.beta.abs()/35,
                            np.log1p(s.vt)/1.4))

def predict(test,train):
    t=test.copy()
    _,j=cKDTree(features(train)).query(features(t),k=125)
    for var in ['KW3','JK','GK','W23','KW4']:
        v=train[var].to_numpy()[j].copy()
        if var=='KW4':
            # A W4 catalogue limit without an uncertainty is not a detection.
            v[~train.e_W4mag.between(.001,.22).to_numpy()[j]]=np.nan
            enough=np.isfinite(v).sum(axis=1)>=30
            v[~enough]=0
        if var=='W23':
            v[~((train.W2mag>7)&(train.e_W2mag<.08)).to_numpy()[j]]=np.nan
            enough=np.isfinite(v).sum(axis=1)>=30
            v[~enough]=0
        med=np.nanmedian(v,axis=1)
        if var in ['KW4','W23']:
            med[~enough]=np.nan
        t['delta_'+var]=t[var]-med
        if var=='KW3':
            t['scatter']=1.4826*np.median(np.abs(v-med[:,None]),axis=1)
            t['scale']=np.maximum(t.scatter,np.sqrt(t.e_W3mag**2+t.e_Ksmag**2+.02**2))
            t['z']=t.delta_KW3/t.scale
            t['excess']=(t.delta_KW3>=.20)&(t.z>=3)
            t['neg']=(t.delta_KW3<=-.20)&(t.z<=-3)
            t['tail']=t.z>=1.645
            t['near_tail']=t.z<=-1.645
            t['local_c_shift']=np.median(train.c.to_numpy()[j],axis=1)-t.c
    t.loc[(t.W2mag<=7)|~t.e_W2mag.between(.001,.08),'delta_W23']=np.nan
    t.loc[~t.e_W4mag.between(.001,.22),'delta_KW4']=np.nan
    return t

def combine(stars,pairs):
    cols=('WISE 2MASS RA_ICRS DE_ICRS Plx e_Plx pmRA pmDE RV e_RV lat beta vt distance RUWE IPDfmp c '
          'Gmag Ksmag e_Ksmag Jmag W1mag W2mag W3mag e_W3mag W4mag e_W4mag dG dK '
          'delta_KW3 delta_KW4 delta_W23 delta_JK delta_GK scale z excess neg tail near_tail '
          'astrometry optical dwarf unique sky local_c_shift').split()
    q=pairs.copy().rename(columns={'primary':'in_primary'})
    for n in ('1','2'):
        q=q.join(stars[cols].add_suffix('_'+n),on='SourceID'+n,validate='many_to_one')
    q['twin']=(q.c_1-q.c_2).abs()<=.25
    q['deltaG']=q.dG_2-q.dG_1
    q['deltaK']=q.dK_2-q.dK_1
    q['grey_2']=q.twin&(q.deltaG>=.25)&(q.deltaK>=.25)&(q.dG_2>.2)&(q.dG_1>-.4)&((q.deltaG-q.deltaK).abs()<.15)
    q['grey_1']=q.twin&(q.deltaG<=-.25)&(q.deltaK<=-.25)&(q.dG_1>.2)&(q.dG_2>-.4)&((q.deltaG-q.deltaK).abs()<.15)
    q['joint_score']=np.minimum(q.z_1,q.z_2)
    q['joint']=q.excess_1&q.excess_2
    q['grey_excess']=(q.grey_1&q.excess_1)|(q.grey_2&q.excess_2)
    return q

def blocks(q,size):
    # Recursive median splits form small covariate-matched exchangeability blocks.
    f=np.column_stack([q.c_2/.35,q.Ksmag_2/1.1,q.lat_2.abs()/30,q.beta_2.abs()/30,
                      np.log1p(q.vt_2)/.9,q.c_1/.55,q.Ksmag_1/1.7])
    def split(idx):
        if len(idx)<2*size:
            return [idx]
        j=np.argmax(f[idx].std(axis=0))
        order=idx[np.argsort(f[idx,j],kind='stable')]
        return split(order[:len(order)//2])+split(order[len(order)//2:])
    return split(np.arange(len(q)))

def permutation(q,n=20000,size=8,seed=30614):
    rng=np.random.default_rng(seed)
    controls=blocks(q,size)
    tests={}
    keys=['excess','tail','neg','near_tail']
    outcomes={k:np.zeros(n,dtype='int16') for k in keys}
    rank1,rank2=[rankdata(q['z_'+j])-(len(q)+1)/2 for j in ('1','2')]
    rho=np.zeros(n)
    for idx in controls:
        ix=idx[np.argsort(rng.random((n,len(idx))),axis=1)]
        for key in keys:
            v=q[key+'_1'].to_numpy()[idx]
            w=q[key+'_2'].to_numpy()[ix]
            outcomes[key]+=np.sum(v&w,axis=1,dtype='int16')
        rho+=np.sum(rank1[idx]*rank2[ix],axis=1)
    norm=np.linalg.norm(rank1)*np.linalg.norm(rank2)
    rho/=norm
    for k in keys+['rank_correlation']:
        if k=='rank_correlation':
            obs=float((rank1@rank2)/norm)
            sim=rho
        else:
            obs=int((q[k+'_1']&q[k+'_2']).sum())
            sim=outcomes[k]
        tests[k]={'observed':obs,'null_mean':float(sim.mean()),
                  'null_95':np.quantile(sim,[.025,.975]).tolist(),
                  'upper_p':float((1+(sim>=obs-1e-12).sum())/(n+1))}
    return tests

def stats(q):
    result={'pairs':len(q),'single_excess_components':int(q.excess_1.sum()+q.excess_2.sum()),
            'grey_pairs':int((q.grey_1|q.grey_2).sum()),'grey_and_IR':int(q.grey_excess.sum()),
            'shuffle':permutation(q),'shuffle_larger_blocks':permutation(q,size=16,seed=5582)}
    result['injected_recovery']={}
    for a in [.20,.30,.50]:
        hit=[]
        for i in ('1','2'):
            r=q['delta_KW3_'+i]+a
            hit.append((r>=.20)&(r>=3*q['scale_'+i]))
        result['injected_recovery'][str(a)]=float((hit[0]&hit[1]).mean())
    return result

def run():
    s,p,train,valid,cuts=subset(load('stars'),load('systems'))
    x=predict(s,train)
    v=predict(valid,train)
    q=combine(x,p)
    primary=q[q.in_primary].copy()
    assert pd.concat([primary.SourceID1,primary.SourceID2]).is_unique
    controls={col:int(v[col].sum()) for col in ['excess','neg','tail','near_tail']}
    controls['n']=len(v)
    result={'sample_flow':cuts,'held_out_field':controls,
            'primary':stats(primary),'twins':stats(primary[primary.twin]),
            'audit':{'joint_pairs':int(q.joint.sum()),'grey_excess_pairs':int(q.grey_excess.sum()),
                     'excess_components':int(q.excess_1.sum()+q.excess_2.sum())}}
    (ROOT/'counts.json').write_text(json.dumps(result,indent=2)+'\n')
    q.sort_values(['in_primary','joint_score'],ascending=False).to_csv(ROOT/'pair_scores.csv',index=False,float_format='%.9g')
    v[['c','Ksmag','lat','beta','vt','delta_KW3','z','excess','tail','neg','near_tail']].to_csv(
        ROOT/'field_validation.csv.gz',float_format='%.7g',compression={'method':'gzip','mtime':0})
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    run()
