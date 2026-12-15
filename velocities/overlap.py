"""Expected overlap of integrated radio templates under orbit uncertainty.

This is an idealized white-noise thought experiment performed without radio
pixels. Each row has equal total energy, uniformly spread over the sweep or
one native channel, whichever is wider. A frequency intercept is optimized using the
hidden truth to illustrate the coverage a template bank would need.
"""
import numpy as np
import pandas as pd
from accuracy import scans, NT, DT, DF
from core import DAY, H1, ROOT
from model import frequency_ratio, ensemble


def profile(q):
    f=(q-1)*H1
    return .5*(f[...,1:]+f[...,:-1]),np.maximum(DF,np.abs(np.diff(f,axis=-1)))


def overlap(c,w,x,y):
    # Unit-energy top hat in each spectrum. Sum over the selected time group.
    cross=np.maximum(0.,np.minimum(c+w/2,x+y/2)-np.maximum(c-w/2,x-y/2))/(w*y)
    return cross.sum(axis=-1)/np.sqrt((1/w).sum(axis=-1)*(1/y).sum(axis=-1))


def best_intercept(c,w,x,y):
    # The overlap of two top hats is a trapezoid in the reference-frequency
    # offset. Sum its slope changes across integrations and take the maximum.
    # This permits the Doppler scaling of a different trial intercept, keeping
    # widths fixed across the small fractional change of search frequency.
    scale=1+c/H1
    mid=(x-c)/scale
    a=(w+y)/(2*scale)
    b=np.abs(w-y)/(2*scale)
    slope=scale/(w*y)
    corners=np.concatenate([mid-a,mid-b,mid+b,mid+a],axis=-1)
    signs=np.concatenate([slope,-slope,-slope,slope],axis=-1)
    order=np.argsort(corners,axis=-1)
    sorted_corners=np.take_along_axis(corners,order,axis=-1)
    gradient=np.cumsum(np.take_along_axis(signs,order,axis=-1),axis=-1)
    area=np.cumsum(gradient[...,:-1]*np.diff(sorted_corners,axis=-1),axis=-1)
    peak=np.argmax(area,axis=-1,keepdims=True)+1
    return np.take_along_axis(sorted_corners,peak,axis=-1)


def main():
    q=scans()
    epochs=q.loc[q.on,'mjd'].to_numpy().reshape(8,3)
    t=epochs[...,None]+np.arange(NT+1)*DT/DAY
    table=[]
    for body,case in [('b','nominal'),('c','nominal'),('b','free_b'),('b','small_e_b')]:
        # All alternatives are measured against the single frozen template.
        c,w=profile(frequency_ratio(t,body))
        draws=ensemble(1024,solution=('free_b' if case=='free_b' else 'nominal'),
                       b_eccentricity_sd=.01 if case=='small_e_b' else 0.)
        x,y=profile(frequency_ratio(t,body,draws=draws))
        for mode,groups in [('one_scan',24),('one_visit',8),('all_visits',1)]:
            s0=c.reshape(1,groups,-1)
            w0=w.reshape(1,groups,-1)
            s1=x.reshape(len(x),groups,-1)
            w1=y.reshape(len(x),groups,-1)
            offset=best_intercept(s0,w0,s1,w1)
            rho=overlap(s0+offset*(1+s0/H1),w0,s1,w1)
            assert np.all((rho>=0)&(rho<1.00001))
            # White-noise S/N of the true swept filter relative to equal line
            # energy concentrated in a single channel of each integration.
            blur=np.sqrt(np.mean(DF/w1,axis=-1))
            for j in range(groups):
                record=dict(body=body,scenario=case,group=mode,index=j)
                for k,v in [('overlap',rho[:,j]),('blur',blur[:,j]),('combined',(rho*blur)[:,j])]:
                    for name,u in zip(('p16','median','p84'),np.quantile(v,[.16,.5,.84])):
                        record[k+'_'+name]=u
                table.append(record)
            print(body,case,mode,'pooled median overlap, blur and combined',tuple(round(float(np.median(v)),4) for v in [rho,blur,rho*blur]),flush=True)
            pool=dict(body=body,scenario=case,group=mode,index=-1)
            for k,v in [('overlap',rho),('blur',blur),('combined',rho*blur)]:
                for name,u in zip(('p16','median','p84'),np.quantile(v,[.16,.5,.84])):
                    pool[k+'_'+name]=u
            table.append(pool)
    pd.DataFrame(table).to_csv(ROOT/'overlap.csv',index=False,float_format='%.8g')


if __name__=='__main__':
    main()
