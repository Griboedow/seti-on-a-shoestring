"""Remove original winners and rerun the round-image experiment."""
import time
import pandas as pd

from joint import ROOT, targets, stack, fit, MODELS
from selected import detections, compete, summarize, save


def run():
    early,late = [pd.read_csv(ROOT/f'{stage}_images.csv.gz') for stage in ('early','late')]
    actual = pd.read_csv(ROOT/'joint.csv')
    rows = []
    for t in targets().itertuples():
        frames = stack(t)
        discovery = early[(early.kepid==t.kepid)&(early.sign==1)&(~early.cadence.isin([t.cad0,t.cad1]))]
        withheld = late[(late.kepid==t.kepid)&(late.sign==1)&(~late.cadence.isin([t.cad2,t.cad3]))]
        joint = actual[(actual.kepid==t.kepid)&(actual.model=='round')].iloc[0]
        for name,location in [('forecast',t),('joint',t._replace(
                east=joint.east,north=joint.north,amplitude=joint.flux0))]:
            for factor in [1,2]:
                start = time.monotonic()
                target = location._replace(amplitude=location.amplitude*factor)
                hits = detections(target,frames,'round',8192)
                samples = []
                nfour = sum(len(h)==4 for h in hits)
                selected = 0
                for i,events in enumerate(hits):
                    if len(events)==4:
                        win = compete(events,discovery,withheld)
                        if win is not None:
                            selected += 1
                            result,_ = fit(*win,MODELS[0])
                            if result is not None:
                                samples.append(dict(kepid=t.kepid,trial=i,**result))
                    if (i+1)%1024==0:
                        print(t.kepid,name,factor,i+1,nfour,selected,len(samples),
                              round(time.monotonic()-start,1),'s',flush=True)
                row = dict(kepid=t.kepid,location=name,factor=factor,trials=len(hits),
                           localized=nfour,selected=selected,valid=len(samples))
                if samples:
                    row.update(summarize(pd.DataFrame(samples),actual)[0])
                rows.append(row)
                pd.DataFrame(rows).to_csv(ROOT/'scratch'/'partial_replacement.csv',index=False)
    save(rows,'replacement')


if __name__ == '__main__':
    (ROOT/'scratch').mkdir(exist_ok=True)
    run()
