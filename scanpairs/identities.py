"""Confirm DR4 identities from positions advanced to Gaia epoch 2017.5."""
from select_sample import ROOT,SCR,np,pd
import io,requests,time

def query(where):
    r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params={'request':'doQuery','lang':'ADQL','format':'csv',
        'query':"select source_id,ra,dec,phot_g_mean_mag,ref_epoch from gaiadr4.gaia_source where "+where},timeout=(12,85))
    r.raise_for_status()
    return pd.read_csv(io.BytesIO(r.content),dtype={'source_id':'int64'})

def main():
    a=pd.read_csv(SCR/'pool.csv')
    ids=np.r_[a.SourceID1,a.SourceID2]
    t=query('source_id in ('+','.join(map(str,ids))+')')
    assert set(t.ref_epoch)=={2017.5}
    records=[]
    for r in a.itertuples():
        row=dict(pair=r.Index+1)
        for k in ('1','2'):
            old=getattr(r,'SourceID'+k)
            dec0=getattr(r,'DE_ICRS'+k)
            c=np.cos(np.deg2rad(dec0))
            ra=getattr(r,'RA_ICRS'+k)+1.5*getattr(r,'pmRA'+k)/3.6e6/c
            dec=dec0+1.5*getattr(r,'pmDE'+k)/3.6e6
            mag=getattr(r,'Gmag'+k)
            b=t[t.source_id==old]
            if not len(b):
                time.sleep(.5)
                b=query(f"1=contains(point('ICRS',ra,dec),circle('ICRS',{ra:.10f},{dec:.10f},0.00028))")
            distance=np.hypot((b.ra-ra)*c,b.dec-dec)*3600
            ok=b[(distance<.5)&(abs(b.phot_g_mean_mag-mag)<.4)]
            if len(ok)!=1:
                print('no unique match',old,ra,dec)
                continue
            q=next(ok.itertuples())
            row.update({name+k:value for name,value in dict(old_id=old,dr4=q.source_id,
                ra=q.ra,dec=q.dec,G=q.phot_g_mean_mag,error=distance.loc[q.Index]).items()})
        if 'dr41' in row and 'dr42' in row:
            row['east']=(row['ra2']-row['ra1'])*np.cos(np.deg2rad(row['dec1']))*3600
            row['north']=(row['dec2']-row['dec1'])*3600
            row['separation']=np.hypot(row['east'],row['north'])
            records.append(row)
    q=pd.DataFrame(records)
    assert len(set(q.dr41)|set(q.dr42))==2*len(q)
    print('matched',len(q),'new ids',(q.dr41!=q.old_id1).sum()+(q.dr42!=q.old_id2).sum(),
          'max separation error',q[['error1','error2']].max().max())
    q.to_csv(ROOT/'systems.csv',index=False,float_format='%.15g')

if __name__=='__main__':main()
