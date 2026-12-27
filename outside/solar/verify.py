"""Recount the image intersections and explicitly insert deficits in the tracks."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[1]


def verify():
    events=pd.read_csv(PROJECT/'smear/events.csv')
    d=pd.read_csv(HERE/'timeline.csv')
    a=pd.read_csv(HERE/'astrometry.csv')
    assert list(d.name)==list(a.name) and not d.name.duplicated().any()
    med=np.median(a[[f'r{k:02d}' for k in range(20)]],axis=1)
    assert np.array_equal(d.use,(med<1.5)&(a.train>=15)&d.complete)
    e=events.bkjd.to_numpy()
    h=events.duration_hours.to_numpy()/48
    hit=(d.bkjd.to_numpy()[:,None]>=e-h)&(d.bkjd.to_numpy()[:,None]<=e+h)
    np.testing.assert_array_equal(hit[d.use].sum(axis=0),[0]*24+[3,29,6,0])
    fixed=d.soho_bkjd.to_numpy()[:,None]
    np.testing.assert_array_equal(hit,(fixed>=e-h)&(fixed<=e+h))
    np.testing.assert_allclose(d.soho_edge_min,((abs(fixed-e)-h)*1440).min(axis=1),atol=.00001)
    x=pd.read_csv(HERE/'apertures.csv.gz')
    tracks=pd.read_csv(HERE/'tracks.csv')
    output=pd.read_csv(HERE/'contrasts.csv')
    power=pd.read_csv(HERE/'injections.csv')
    for cell in output.itertuples():
        event=cell.event
        times=d.query('use and block==@cell_block',local_dict={'cell_block':int(event!=25)})
        edge=times.soho_edge_min if cell.clock=='corrected' else times.edge_min
        times=times[abs(edge)>cell.buffer]
        col=cell.aperture
        z=x.pivot(index='track',columns='name',values=col)[times.name].dropna()
        zero=times.event.to_numpy()==0
        during=times.event.to_numpy()==event
        background=z.loc[
            z.index.intersection(tracks.loc[tracks.kind=='offset','track'])].to_numpy()
        obs=z.loc[0].to_numpy()
        assert len(background)==cell.offsets and during.sum()==cell.frames
        baseline=np.median(background[:,zero],axis=1)
        level=np.median(obs[zero])-np.median(baseline)
        loss=np.median(obs[zero])-np.median(obs[during])
        null=baseline-np.median(background[:,during],axis=1)
        np.testing.assert_allclose([level,loss,(1+sum(null>=loss))/(1+len(null))],
                                   [cell.baseline,cell.loss,cell.upper],atol=1.e-8)
        mask=(power.clock==cell.clock)&(power.event==event)&(power.aperture==col)&(power.buffer==cell.buffer)
        for test in power[mask].itertuples():
            amount=1 if test.factor=='total' else float(test.factor)*events.depth_ppm.iloc[event-1]*1.e-6
            count=0
            for i,row in enumerate(background):
                injected=row[during]-max(0.,level)*amount
                value=baseline[i]-np.median(injected)
                if (1+sum(np.delete(null,i)>=value))/len(null)<=.01:
                    count+=1
            assert test.hits==count
    print(len(d),'frames,',len(output),'contrasts,',len(power),'injection sets verified')


if __name__=='__main__':
    verify()
