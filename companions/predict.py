"""Freeze predicted 2010 AllWISE W3 minus W1 shifts without reading any W3 image."""
from blend import table, CHECK
from service import *

PRIMARY=("C23","C34","C43")


def predictions():
    stars=table()
    priors={r["code"]:r for r in load("colour_offsets.csv") if r["method"]=="matched_snr"}
    result=[]
    for code in CHECK:
        r=stars.loc[code]
        prior=priors[code]
        f1=num(prior,"excess_share_w1")
        f2=num(prior,"excess_share_w2")
        f3=1.-10**(-.4*(r.mean_pred_W2_mag-r.w3mpro))
        pm=np.array([r.pmra,r.pmdec])*.001
        delta=np.array([num(prior,"east")-num(prior,"median_e"),num(prior,"north")-num(prior,"median_n")])
        t3=2000.+(r.w3mjd_mean-51544.5)/365.25
        t1=2000.+(r.w1mjd_mean-51544.5)/365.25
        d=delta/(f2-f1)+pm*(2014.5-t3)
        shift=(f3-f1)*d+(1.-f1)*pm*(t3-t1)
        result.append(dict(code=code,primary=int(code in PRIMARY),designation=r.DESIGNATION,
                           ra=r.ra_2,dec=r.dec_2,w1=r.w1mpro,w3=r.w3mpro,w3_err=r.w3mpro_error,
                           f1=f1,f2=f2,f3=f3,east=shift[0],north=shift[1],
                           length=np.linalg.norm(shift),pa_deg=np.rad2deg(np.arctan2(*shift))%360.))
    return result


if __name__=="__main__":
    save("positions.csv",predictions())
