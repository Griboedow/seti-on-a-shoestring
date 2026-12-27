"""Offline contrast and power checks in native camera count-rate units."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[1]
COLUMNS=['r15','r25','r35']


def mad(a):
    return 1.4826*np.median(np.abs(a-np.median(a)))


def main():
    events=pd.read_csv(PROJECT/'smear/events.csv').set_index('event')
    d=pd.read_csv(HERE/'timeline.csv')
    x=pd.read_csv(HERE/'apertures.csv.gz').merge(d[d.use],on='name',validate='many_to_one')
    meta=pd.read_csv(HERE/'tracks.csv',dtype={'source_id':str}).set_index('track')
    measurements=[]
    trials=[]
    controls=[]
    for clock,buffer in [('header',0),('header',2),('corrected',2)]:
        edge=x.soho_edge_min if clock=='corrected' else x.edge_min
        good=x[edge.abs()>buffer]
        for block,g in good.groupby('block'):
            keep=~g[COLUMNS].isna().any(axis=1).groupby(g.track).any()
            g=g[g.track.isin(keep.index[keep])]
            stars=meta.loc[keep.index[keep]]
            blank=stars.kind=='offset'
            assert blank.sum()>=100 and stars.iloc[0].kind=='target'
            y=g.groupby(['track','event'])[COLUMNS].median()
            base=y.xs(0,level='event')
            if buffer==0:
                controls.append(stars.join(base).assign(block=block).reset_index())
            for event in sorted(set(g.event)-{0}):
                diff=base-y.xs(event,level='event')
                sizes=g[g.track==0].event.value_counts()
                for key in COLUMNS:
                    field=base.loc[blank,key].to_numpy()
                    loc=np.median(field)
                    scatter=mad(field)
                    source=base.loc[0,key]-loc
                    null=diff.loc[blank,key].to_numpy()
                    observed=diff.loc[0,key]
                    upper=(1+sum(null>=observed))/(1+len(null))
                    use=source>3*scatter
                    nominal=events.loc[event,'depth_ppm']*1e-6
                    measurements.append(dict(clock=clock,buffer=buffer,event=event,aperture=key,
                        frames=sizes[event],baseline_frames=sizes[0],offsets=len(null),
                        out_median=base.loc[0,key],control_median=loc,baseline=source,
                        scale=scatter,ratio=source/scatter,detected=use,
                        loss=observed,fraction=observed/source if use else np.nan,
                        control_loss=np.median(null),control_mad=mad(null),
                        control_q99=np.quantile(null,.99),nominal_loss=source*nominal,
                        upper=upper,passes=use and sizes[event]>=3 and sizes[0]>=10 and upper<=.01))
                    # Difference of medians is translation equivariant. Impose
                    # the same count-rate decrement in every in-box sample.
                    # Control rank omits the track being tested. The estimated
                    # signal level is hypothetical if detection fails.
                    for factor in [0,1,10,100,'total']:
                        added=max(source,0)*(1. if factor=='total' else nominal*factor)
                        rivals=(null[None,:]>=(null+added)[:,None])
                        np.fill_diagonal(rivals,False)
                        rank=(rivals.sum(axis=1)+1)/len(null)
                        trials.append(dict(clock=clock,buffer=buffer,event=event,aperture=key,
                            factor=factor,decrement=added,controls=len(null),hits=sum(rank<=.01)))
    summary=pd.DataFrame(measurements)
    summary.to_csv(HERE/'contrasts.csv',index=False,float_format='%.10g')
    pd.DataFrame(trials).to_csv(HERE/'injections.csv',index=False,float_format='%.10g')
    pd.concat(controls).to_csv(HERE/'controls.csv',index=False,float_format='%.10g')
    print(summary.query('buffer==0').round(5).to_string(index=False))
    print(pd.DataFrame(trials).query('aperture=="r25" and buffer==0').to_string(index=False))


if __name__=='__main__':
    main()
