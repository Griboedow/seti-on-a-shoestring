"""An area-only prediction from published temperatures, independent of the late flux."""
from levels import *
from astropy.io import fits
from scipy.constants import h,k,c
import requests
sys.path.insert(0,str(ROOT.parent))
from ring.inputs import WISE,resource

# Contardo and Hogg, arXiv:2403.18941, Table 2, Gaia DR3, K.
TEMP={"1938237827799536512":450.,"2886776063720502144":895.,"6727198140355736448":940.}
HASH="6ade5b074dc7652e08c4de7767969126b7e48fdf4b6295bbf7f44e22d33ec1e9"

def filters():
    v=fits.getdata(resource("vega.fits"),1)
    w1=SCR/"RSR-W1.txt"
    if not w1.exists():
        r=requests.get(WISE+w1.name,timeout=60)
        r.raise_for_status()
        w1.write_bytes(r.content)
    assert hashlib.sha256(w1.read_bytes()).hexdigest()==HASH
    for p,zero in [(w1,309.54),(resource("RSR-W2.txt"),171.787)]:
        micron,rsp=np.loadtxt(p,usecols=(0,1)).T
        wave=micron*1.e-6
        vega=np.interp(micron*1.e4,v["WAVELENGTH"],v["FLUX"])*1.e7
        weight=wave*rsp
        yield wave,zero*weight/np.trapezoid(vega*weight,wave)

def ratio(temp,band):
    values=[]
    for w,f in band:
        b=1./(w**5*np.expm1(h*c/(k*w*temp)))
        values.append(np.trapezoid(b*f,w))
    return values[0]/values[1]

def main():
    q=pd.read_csv(ROOT/"predictions.csv",dtype={"name":str})
    assert set(q.name)==set(TEMP)
    band=list(filters())
    out=[]
    for r in q.itertuples():
        t=TEMP[r.name]
        predicted=ratio(t,band)
        f1=r.hi1-r.lo1
        f2=r.hi2-r.lo2
        e1=f1/r.snr1
        e2=f2/r.snr2
        out.append(dict(field=r.field,name=r.name,model_K=t,model_ratio=predicted,
              measured_ratio=f1/f2,measured_delta1_mJy=f1,measured_delta2_mJy=f2,
              expected_delta1_mJy=f2*predicted,conditional_scatter=np.hypot(e1,predicted*e2),
              residual_scale=(f1-predicted*f2)/np.hypot(e1,predicted*e2)))
    a=pd.DataFrame(out)
    print(a.round(4).to_string(index=False))
    a.to_csv(ROOT/"thermal.csv",index=False,float_format="%.11g",lineterminator="\n")

if __name__=="__main__":main()
