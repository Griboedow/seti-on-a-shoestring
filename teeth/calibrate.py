"""Verify the absolute clock with a HARPS laser and measure both fibres independently."""
import hashlib,io,tarfile,requests
from astropy.io import fits
from scipy.ndimage import uniform_filter1d
from spectrum import *

URL='https://dataportal.eso.org/dataPortal/file/HARPS.2015-04-09T02:37:07.382.tar'
SHA='2274496cf72d797e6cfd29eff1a358c59131e71479c29e67384748616f043f76'

SECOND='https://dataportal.eso.org/dataPortal/file/HARPS.2015-04-10T03:45:45.461.tar'
SHA2='c595784a3e0e9eb8a98dab28776944e79fe89069725f9d3688397322fd88e494'

def fibres(night):
    dest,url,digest=(SCR/'HD75289.tar',URL,SHA) if night==1 else (SCR/'HD75289-2.tar',SECOND,SHA2)
    if not dest.exists():
        r=requests.get(url,timeout=180)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==digest
        dest.write_bytes(r.content)
    raw=dest.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==digest
    return read_fibres(raw)

def read_fibres(raw):
    result={}
    with tarfile.open(fileobj=io.BytesIO(raw)) as tar:
        for obj in tar:
            if not obj.name.endswith(('s1d_A.fits','s1d_B.fits')):continue
            with fits.open(io.BytesIO(tar.extractfile(obj).read())) as g:
                h=g[0].header
                assert h['OBJECT']=='HD75289'
                y=g[0].data.astype(float)
                w=h['CRVAL1']+h['CDELT1']*(np.arange(len(y))+1.-h['CRPIX1'])
                ok=np.isfinite(y)&(y>0)
                c=uniform_filter1d(np.where(ok,y,0.),501)
                support=uniform_filter1d(ok.astype(float),501)
                a=np.where(ok&(support>.7)&(c>50.),y*support/np.maximum(c,1.)-1,np.nan)
                for lo,hi in [(5295,5345),(5863,5965),(6260,6340),(6450,6615)]:
                    a[(w>=lo)&(w<=hi)]=np.nan
                result[obj.name[-6]]=(w,np.clip(a,-1.,12.),h.get('ESO DRS BERV',0.))
    assert set(result)=={'A','B'}
    return result

def verify(w,a):
    rows=[]
    pairs=np.stack(list(transforms(w,a)))
    for b,(ix,y) in enumerate(zip(GROUP,grid(w,a))):
        for v in [-287.44,-115.72,0.,43.117,257.205]:
            for q in Q[[0,1941,21713,53011,-1]]:
                exact=direct(ix,y,q,v)
                approx=shift(pairs[b],v,q)
                rows.append(dict(band=b,v=v,q=q,exact_real=exact.real,exact_imag=exact.imag,
                    abs_error=abs(exact-approx),error_per_rms=abs(exact-approx)/np.linalg.norm(y)))
    d=pd.DataFrame(rows)
    d.to_csv(ROOT/'interpolation.csv',index=False)
    print('max error in white-noise rms units',d.error_per_rms.max())
    assert d.error_per_rms.max()<.002
    # In a velocity permutation, the rows are nights and columns are trial velocities.
    A=np.array([pairs[0],pairs[1]])
    v=np.array([-185.,23.])
    q=Q[17435]
    np.testing.assert_allclose(shift(A,v,q),[[shift(row,vel,q) for vel in v] for row in A],atol=1.e-6)

def measure(night):
    f=fibres(night)
    if night==1:verify(*f['A'][:2])
    output={}
    rows=[]
    for name,key,v in [('laser','B',0.),('star_raw','A',0.),('star_local','A',f['A'][2])]:
        w,a,_=f[key]
        z,scale=stacked([(np.stack(list(transforms(w,a))),v)])
        ids,phi=peaks(z)
        if key=='B':
            k=ids[0]
            ref=phi[k]
        for j in np.r_[k,ids]:
            ph=ref if j==k else phi[j]
            blue,red=project(z[:,j],ph)
            rows.append(dict(night=night,series=name,velocity_kms=v,reference=j==k,q=Q[j],ps=DELAY[j],GHz=M/Q[j],
                  fixed_phase=ph,blue=blue,red=red,blue_modulus=abs(z[0,j]),red_modulus=abs(z[1,j]),
                  phase_difference=np.angle(z[0,j]*np.conj(z[1,j]))))
        output[name]=z
    tab=pd.DataFrame(rows).drop_duplicates()
    print(tab[['series','q','GHz','blue','red','phase_difference']].to_string(index=False))
    np.savez_compressed(SCR/f'calibration{night}.npz',**output)
    return tab

if __name__=='__main__':
    pd.concat([measure(1),measure(2)]).to_csv(ROOT/'calibration.csv',index=False)
