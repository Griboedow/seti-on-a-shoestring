"""Match two pre-existing M5 V lists without opening spectral-image data.

Use the repository Python environment and GCNS files from twins/fetch.py.
Newton et al. (2014) Table 6 supplies Na equivalent width (angstrom),
Ks (mag), RV (km/s), and J2000 astrometry. The dimensionless CO template
coefficient is the local SpeX projection from absorption/{structure,repeat}.
The 40+40 groups preserve their input order. No spectral ranking is applied.

Each accepted id is the sole GCNS star within 2 arcsec at J2000, with
|delta Ks| < 0.05 mag, total motion difference < 50 mas/yr and no nearest
ID shared by two standards. Candidate IDs flag ambiguous cases. Keep Gaia
identifiers as strings when reading the CSV. Positions are degrees, Gaia
motions are mas/yr and include the cosine factor in RA. Linear propagation
omits annual parallax and perspective acceleration. The Gaia neighbour
screen covers 20 arcsec at 2025.85 with missing motions assumed zero.
2MASS neighbours refer to scan dates. Both lists are magnitude limited.
"""
from pathlib import Path
import gzip
import io
import time
import hashlib
import requests
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy import units as u

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
CACHE = REPO/'sodium'/'scratch'
CACHE.mkdir(exist_ok=True, parents=True)
VIZ = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
LHS = 'J0605+6049'
inputs = []


def meta(name, params):
    file = CACHE/name
    url = requests.Request('GET', VIZ, params=params).prepare().url
    if not file.exists():
        for i in range(3):
            try:
                r = requests.get(url, timeout=(15,90))
                r.raise_for_status()
                assert b'#Column' in r.content and len(r.content)<1_000_000 and b'#ERROR' not in r.content
                file.write_bytes(r.content)
                time.sleep(2)
                break
            except (requests.RequestException,AssertionError):
                if i == 2:
                    raise
                time.sleep(20*(1+i))
    raw = file.read_bytes()
    inputs.append(dict(file=name,url=url,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()))
    lines = [s for s in raw.decode('utf-8').splitlines() if s.strip() and not s.startswith('#')]
    rows = [lines[0]]+[s for s in lines[1:] if s.split('\t',1)[0].strip().isdigit()]
    return pd.read_csv(io.StringIO('\n'.join(rows)),sep='\t',dtype=str).apply(lambda s:s.str.strip())


def newton():
    p = REPO/'absorption'
    a = pd.read_csv(p/'structure_stars.csv',usecols=['name','Na_A','coefficient','correlation','head'])
    a = a.merge(pd.read_csv(p/'mearth.csv',usecols=['name','ks','rv']),validate='one_to_one')
    b = pd.read_csv(p/'repeat_stars.csv',usecols=['name','Na_A','coefficient','corr','head','ks','rv','used'])
    assert len(a)==41 and len(b)==40 and b.used.all()
    a = a[a.name!=LHS].assign(group='structure')
    b = b.rename(columns={'corr':'correlation'}).drop(columns='used').assign(group='repeat')
    s = pd.concat([a,b], ignore_index=True)
    assert len(s)==s.name.nunique()==80 and LHS not in s.name
    for folder in ('absorption','chemistry'):
        src = REPO/folder/'scratch'/'newton.tsv'
        if src.exists() and not (CACHE/'newton.tsv').exists():
            (CACHE/'newton.tsv').write_bytes(src.read_bytes())
    n = meta('newton.tsv',{'-source':'J/AJ/147/20/table6','-out.max':1500,'-out.all':1})
    n['name']=n.Name.str.removeprefix('LSPM ')
    n=n[n.name.isin(s.name)]
    assert len(n)==n.name.nunique()==80 and (n.SpT=='M5V').all()
    q = s.merge(n,on='name',validate='one_to_one')
    for l,r in [('ks','Kmag'),('Na_A','EWNa'),('rv','RV')]:
        np.testing.assert_allclose(q[l],q[r].astype(float))
    pos=SkyCoord(q.RAJ2000.to_numpy(),q.DEJ2000.to_numpy(),unit=(u.hourangle,u.deg))
    q['ra00'],q['dec00']=pos.ra.deg,pos.dec.deg
    q['pmra_newton']=1000*q.pmRA.astype(float)
    q['pmdec_newton']=1000*q.pmDE.astype(float)
    return q[['name','group','SpT','ks','Na_A','e_EWNa','coefficient','correlation','head','EWCa','H2O-K2',
              '[Fe/H]','rv','e_RV','m_Name','J1','f_Kmag','ra00','dec00','pmra_newton','pmdec_newton']]


def gcns(name):
    with gzip.open(REPO/'twins'/'data'/(name+'.tsv.gz'),'rt',encoding='utf-8') as f:
        cols=next(s for s in f if s.strip() and not s.startswith('#')).strip().split('\t')
        next(f)
        next(f)
        return pd.read_csv(f,names=cols,sep='\t',skipinitialspace=True,comment='#',low_memory=False)


def at(data, year):
    p=SkyCoord(data.RA_ICRS.to_numpy(),data.DE_ICRS.to_numpy(),unit='deg')
    return p.spherical_offsets_by(data.pmRA.to_numpy()*(year-2016)*u.mas,
                                  data.pmDE.to_numpy()*(year-2016)*u.mas)


def match():
    q=newton()
    g=gcns('stars')
    assert g.GaiaEDR3.dtype.kind=='i' and g.GaiaEDR3.is_unique and len(g)==331312
    g['id']=g.GaiaEDR3.astype(str)
    g['2MASS']=g['2MASS'].str.strip()
    g['WISE']=g.WISE.str.strip()
    g['shared_2mass']=g['2MASS'].notna() & g['2MASS'].duplicated(keep=False)
    g['shared_wise']=g.WISE.notna() & g.WISE.duplicated(keep=False)
    pairs=gcns('systems')
    g['gcns_system']=g.GaiaEDR3.isin(pd.concat([pairs.SourceID1,pairs.SourceID2]))
    pos=SkyCoord(q.ra00,q.dec00,unit='deg')
    j,dist,_=pos.match_to_catalog_sky(pos,nthneighbor=2)
    q['other_standard_30as']=np.where(dist.arcsec<=30,q.name.to_numpy()[j],'')
    q['other_standard_sep_as']=np.where(dist.arcsec<=30,dist.arcsec,np.nan)
    g0=at(g,2000.)
    i,d,_=pos.match_to_catalog_sky(g0)
    d2=pos.match_to_catalog_sky(g0,nthneighbor=2)[1]
    sub=g.iloc[i].reset_index(drop=True)
    q['sep00_as']=d.arcsec
    q['second00_as']=d2.arcsec
    q['dpm_masyr']=np.hypot(q.pmra_newton-sub.pmRA,q.pmdec_newton-sub.pmDE)
    q['dks']=sub.Ksmag-q.ks
    q['unique00']=(q.sep00_as<2)&(q.second00_as>=2)
    q['same_Ks']=q.dks.abs()<.05
    q['same_pm']=q.dpm_masyr<50
    q['duplicate_best']=sub.id.duplicated(keep=False)
    q['match']=q.unique00 & q.same_Ks & q.same_pm & ~q.duplicate_best
    sub['bp_rp']=sub.BPmag-sub.RPmag
    sub['mk']=sub.Ksmag+5*np.log10(sub.Plx)-10
    sub['mg']=sub.Gmag+5*np.log10(sub.Plx)-10
    future=at(sub,2025.85)
    sub['ra25'],sub['dec25']=future.ra.deg,future.dec.deg
    sub['beta']=future.barycentrictrueecliptic.lat.deg
    sub['b']=future.galactic.b.deg
    cols=('id RA_ICRS DE_ICRS pmRA pmDE Plx e_Plx RUWE IPDfmp GCNSprob WDprob '
          'Gmag BPmag RPmag bp_rp mg mk 2MASS Jmag Hmag Ksmag e_Ksmag WISE W1mag W2mag '
          'gcns_system shared_2mass shared_wise ra25 dec25 beta b').split()
    return pd.concat([q,sub[cols]],axis=1)


def moving(q, year):
    p=SkyCoord(q.ra00.to_numpy(),q.dec00.to_numpy(),unit='deg')
    return p.spherical_offsets_by(q.pmra_newton.to_numpy()*(year-2000)*u.mas,
                                  q.pmdec_newton.to_numpy()*(year-2000)*u.mas)


def cones(q,gaia):
    label,src,radius,epoch,columns = (
        ('gaia','I/355/gaiadr3',35,2025.85,
         'Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,e_Plx,Gmag,BPmag,RPmag,RUWE,IPDfmp,Dup,NSS,VarFlag,2MASS') if gaia else
        ('mass','II/246/out',45,2000.,
         '2MASS,RAJ2000,DEJ2000,JD,Kmag,e_Kmag,Qflg,Rflg,Bflg,Cflg,prox,Xflg,dup'))
    rows=[]
    parts=[(i,q.iloc[i:i+10]) for i in range(0,len(q),10)]
    if gaia:
        fast=np.hypot(q.pmra_newton,q.pmdec_newton)>1400
        parts.append((len(q),q[fast]))
    for i,part in parts:
        if i==len(q):
            radius=80
        coords=moving(part,epoch)
        centre=''.join(f'{a:.8f} {d:+.8f}\n' for a,d in zip(coords.ra.deg,coords.dec.deg))
        params={'-source':src,'-c':'<<\n'+centre,'-c.rs':radius,'-out.add':'_q,_r',
                '-out.max':'unlimited','-out':columns}
        h=hashlib.sha256(centre.encode()).hexdigest()[:8]
        f=meta(f'{label}_{i:02}_{h}.tsv',params)
        assert not set(columns.split(','))-set(f)
        f['name']=part.name.to_numpy()[f._q.astype(int)-1]
        rows.append(f)
    out=pd.concat(rows,ignore_index=True)
    label='Source' if gaia else '2MASS'
    out=out.drop_duplicates(['name',label]).reset_index(drop=True)
    return out


def previous(q):
    """Use published target lists only, regardless of earlier fit quality."""
    ids={'binary':{'1005873614080407296'},'secondary':{'6790307118467895040','6790307049748417792'}}
    for tag in ['colour/targets','edge/targets','photosphere/targets','lowmass/stars',
                'lowmass/registration_stars','secondary/anchor_stars']:
        col='source_id' if tag.startswith('lowmass') else 'id'
        v=pd.read_csv(REPO/(tag+'.csv'),usecols=[col],dtype=str)
        ids.setdefault(tag.split('/')[0],set()).update(v[col])
    cw=pd.read_csv(REPO/'spherex'/'targets.csv',usecols=['ra25','dec25'])
    c=SkyCoord(cw.ra25,cw.dec25,unit='deg')
    assert moving(q,2025.85).match_to_catalog_sky(c)[1].arcsec.min()>30
    q['prior_sets']=['|'.join(k for k in ids if src in ids[k]) for src in q.id]
    q['prior_spherex']=q.prior_sets!=''
    for field in ('chemistry','absorption'):
        ref=pd.read_csv(REPO/field/'matches.csv',usecols=['id','newton_Name'],dtype=str)
        ref['name']=ref.newton_Name.str.removeprefix('LSPM ')
        check=q.merge(ref[['name','id']],on='name',suffixes=('','_ref'))
        assert (check.id==check.id_ref).all() and check.prior_spherex.all()
    return q


def neighbours(q):
    """Inspect Gaia at epoch 2025.85 and 2MASS at each scan epoch, as metadata only."""
    a=cones(q,True)
    h=cones(q,False)
    for k in ['RA_ICRS','DE_ICRS','pmRA','pmDE','Gmag']:
        a[k]=pd.to_numeric(a[k],errors='coerce')
    for k in ['RAJ2000','DEJ2000','Kmag','JD']:
        h[k]=pd.to_numeric(h[k],errors='coerce')
    # A missing motion is assumed zero for the neighbour screen only.
    a['no_motion']=a.pmRA.isna()|a.pmDE.isna()
    a[['pmRA','pmDE']]=a[['pmRA','pmDE']].fillna(0.)
    stars=q.set_index('name')
    base=stars.loc[a.name]
    a['sep25']=at(a,2025.85).separation(at(base,2025.85)).arcsec
    base=stars.loc[h.name]
    epoch=2000.+(h.JD.to_numpy()-2451545.)/365.25
    h['sep_obs']=SkyCoord(h.RAJ2000,h.DEJ2000,unit='deg').separation(at(base,epoch)).arcsec
    out=[]
    for name,r in stars[stars.match].iterrows():
        g=a[a.name==name]
        t=h[h.name==name]
        g0=g[g.Source==r.id]
        t0=t[t['2MASS']==r['2MASS']]
        assert len(t0)==1 and abs(t0.Kmag.item()-r.Ksmag)<.001
        assert len(g0)==1, name
        star=g0.iloc[0]
        u=t0.iloc[0]
        v=dict(name=name,Dup=star.Dup,NSS=star.NSS,VarFlag=star.VarFlag,
               gaia_same_2mass=star['2MASS']==r['2MASS'],tmass_sep_obs_as=u.sep_obs,
               tmass_prox_as=u.prox,tmass_dup=u.dup,Qflg=u.Qflg,Rflg=u.Rflg,
               Bflg=u.Bflg,Cflg=u.Cflg,Xflg=u.Xflg)
        gn=g[(g.Source!=r.id)&(g.sep25<=20)].sort_values('sep25')
        tn=t[t['2MASS']!=r['2MASS']].sort_values('sep_obs')
        v['gaia_n12']=int((gn.sep25<=12).sum())
        v['gaia_n20']=len(gn)
        v['gaia_no_pm20']=int(gn.no_motion.sum())
        v['gaia_Gmin12']=gn.loc[gn.sep25<=12,'Gmag'].min()
        if len(gn):
            n=gn.iloc[0]
            v.update(gaia_near_id=n.Source,gaia_near_as=n.sep25,gaia_near_G=n.Gmag)
        if len(tn) and tn.iloc[0].sep_obs<=20.:
            n=tn.iloc[0]
            v.update(tmass_near_id=n['2MASS'],tmass_near_Ks=n.Kmag,tmass_near_as=n.sep_obs)
        out.append(v)
    return pd.DataFrame(out)


def run():
    inputs.clear()
    q=match()
    # Do not let an unrelated nearest star masquerade as an identification.
    q['candidate_id']=q.id.where(q.sep00_as<2)
    q['match_issue']=['|'.join(label for label,flag in (
        ('outside_2as',r.sep00_as>=2),('multiple_2as',r.second00_as<2),
        ('shared_best',r.duplicate_best),('Ks_missing_or_different',not r.same_Ks),
        ('motion_difference',not r.same_pm)) if flag) for r in q.itertuples()]
    sub=q.columns[q.columns.get_loc('id'):q.columns.get_loc('candidate_id')]
    q[sub]=q[sub].where(q.match,axis=0)
    q=previous(q)
    extra=neighbours(q)
    q=q.merge(extra,how='left',on='name',validate='one_to_one')
    assert q.id.dropna().is_unique and (q.match==q.id.notna()).all()
    assert q.loc[q.match,'tmass_sep_obs_as'].max()<2.
    cols = ('name candidate_id match_issue prior_sets NSS Dup VarFlag IPDfmp Cflg Qflg '
            'gaia_n12 gaia_near_as gaia_near_G Gmag tmass_near_Ks tmass_near_as').split()
    q[cols].to_csv(HERE/'neighbours.csv',index=False,lineterminator='\n',float_format='%.9g')
    pd.DataFrame(inputs).to_csv(HERE/'catalogue_inputs.csv',index=False,lineterminator='\n')
    return q


if __name__=='__main__':
    run()
