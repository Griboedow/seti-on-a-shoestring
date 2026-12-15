"""Freeze nonoverlapping discovery and independent-clock follow-up visits."""
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from metadata import ROOT,CACHE
from predict import direction,AS,table

ORDER=['sd_t_d','grb_fluence','tc','source_id']
FIELDS=['role','source_id','TICID','sector','Camera','CCD','Tmag','RA','Dec','separation',
        'ra','dec','pc','parallax','parallax_error','zp','px','epx','ruwe','pmra','pmdec',
        'radial_velocity','radial_velocity_error','phot_g_mean_mag','bp_rp','grb_burst',
        'grb_fluence','grb_peak','grb_bright','grb_very_bright','start','end','tc','delay_d',
        'angle_deg','sd_t_d','sd_plx_d','sd_pos_d','sd_pm_s','sd_vr_s','motion_h',
        'curvature_s','sigma_d']


def choose(x):
    first=x[x.grb_bright & (x.sd_t_d<=2.)].sort_values(ORDER,ascending=[True,False,True,True])
    a=first.drop_duplicates('source_id').copy()
    old=pd.read_csv(ROOT.parent/'echoes/targets.csv')
    prior=set(old.TIC)|set(old.alternate)
    info={'bright_precise_pairs':len(first),'unique_stars':len(a),'prior_TICs':int(a.TICID.isin(prior).sum())}
    a=a[~a.TICID.isin(prior)].reset_index(drop=True)
    near=cKDTree(direction(a.ra,a.dec)).query_pairs(120*AS)
    drop={max(i,j) for i,j in near}
    a=a.drop(index=list(drop)).copy()
    info['removed_close']=len(drop)
    a['role']='discovery'
    # No sector may be reused. All retained observations of a given system
    # are separated by at least 30 days and have disjoint time ranges.
    allowed=x[(x.grb_fluence.ge(10)|x.grb_peak.ge(1))&(x.sd_t_d<=5.)&x.source_id.isin(a.source_id)]
    allowed=allowed.sort_values(['grb_bright',*ORDER],ascending=[False,True,False,True,True])
    occupied={z.source_id:[z] for z in a.itertuples()}
    ix=[]
    for z in allowed.itertuples():
        used=occupied[z.source_id]
        if len(used)>=4:continue
        if any(z.sector==w.sector or z.grb_burst==w.grb_burst or abs(z.tc-w.tc)<30 or
               not(z.end<w.start or z.start>w.end) for w in used):continue
        used.append(z)
        ix.append(z.Index)
    h=x.loc[ix].copy()
    h['role']='holdout'
    assert not h.duplicated(['source_id','sector']).any()
    assert not h.duplicated(['source_id','grb_burst']).any()
    y=pd.concat([a,h],ignore_index=True)
    y['sigma_d']=np.hypot(y.sd_t_d,10/1440.)
    y=y[FIELDS].sort_values(['role','source_id','tc']).reset_index(drop=True)
    assert not y.duplicated(['TICID','sector']).any()
    assert y.groupby('source_id').TICID.nunique().max()==1
    assert y.groupby('TICID').source_id.nunique().max()==1
    info.update(discovery=len(a),independent=len(h),repeat_targets=h.source_id.nunique(),
                distinct_clocks=y.grb_burst.nunique(),primary_clocks=a.grb_burst.nunique(),
                unique_sectors=y.sector.nunique(),bright_h=int(h.grb_bright.sum()),
                primary_very_bright=int(a.grb_very_bright.sum()))
    info['primary_mean_exp_2sd']=float(np.mean(np.minimum(a.tc+2*a.sd_t_d,a.end)-np.maximum(a.tc-2*a.sd_t_d,a.start)))
    info['primary_median_sigma_d']=float(a.sd_t_d.median())
    info['primary_motion_h_absmax']=float(a.motion_h.abs().max())
    info['primary_motion_h_absmedian']=float(a.motion_h.abs().median())
    info['primary_median_pos_min']=float(a.sd_pos_d.median()*1440.)
    info['primary_median_plx_d']=float(a.sd_plx_d.median())
    info['primary_max_curvature_s']=float(a.curvature_s.max())
    info['excluded_prior_ids']=sorted(int(t) for t in (set(first.TICID)&prior))
    return y,info


def main():
    x=table()
    y,info=choose(x)
    y.to_csv(ROOT/'forecast.csv',index=False,float_format='%.14g')
    (ROOT/'sample.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')
    print(info)


if __name__=='__main__':main()
