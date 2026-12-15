"""Verify a different integration by scan against the telescope archive."""
import hashlib
import numpy as np
import pandas as pd
from archive_index import read, ROOT, SCR
from remote_h5 import cutout

def run():
    frames,meta=read()
    files=pd.read_csv(ROOT/'archive_index.csv')
    checks=[]
    downloaded=0
    for rec in files.to_dict('records'):
        name,scan=rec['candidate'],rec['scan']
        i=[7,12,2,14,4,0][scan]
        m=meta[(meta.candidate==name)&(meta.scan==scan)].iloc[0]
        freq,original,h=cutout(rec,m.mid_MHz,4104,rows=[i],limit=5_000_000)
        # Compare *all* 96 time rows for this candidate to catch transpositions.
        released=frames[name].reshape(-1,4096)
        peaks=[]
        for start in range(9):
            eq=np.mean(released==original[0,start:start+4096],axis=1)
            peaks.append(eq)
        a=np.array(peaks)
        j,best=np.unravel_index(a.argmax(),a.shape)
        matched=original[0,j:j+4096]
        hfile=hashlib.sha256(matched.astype('<f4').tobytes()).hexdigest()
        hpub=hashlib.sha256(frames[name][scan,i].astype('<f4').tobytes()).hexdigest()
        info=dict(candidate=name,scan=scan,time_row=i,source=h['source_name'],
            time_error_s=(h['tstart']-m.tstart)*86400,step_error_s=h['tsamp']-m.tsamp,
            fch1_error_Hz=(h['fch1']-m.fch1)*1e6,foff_error_Hz=(h['foff']-m.foff)*1e6,
            ra_deg=h['src_raj']*15,dec_deg=h['src_dej'],ntime=h['nt'],
            raw_first_index=h['first_native_index']-j,delta_low_bins=(freq[j]-m.low_MHz)*1e6/m.channel_hz,
            delta_high_bins=(freq[j+4095]-m.high_MHz)*1e6/m.channel_hz,best_scan=best//16,best_row=best%16,
            identical_bins=int(a[j,best]*4096),runner_up_bins=int(np.sort(a.ravel())[-2]*4096),
            sha256_raw=hfile,sha256_cutout=hpub)
        print(name,scan,h['source_name'],info['identical_bins'],info['best_scan'],info['best_row'],flush=True)
        checks.append(info)
        pd.DataFrame(checks).to_csv(ROOT/'source_check.csv',index=False,float_format='%.12g')
        downloaded+=h['downloaded_bytes']
        if downloaded>180_000_000:
            raise RuntimeError('Stop at 180 MB of new source verification data')

if __name__=='__main__':
    run()
