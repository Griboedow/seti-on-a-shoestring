"""Post-analysis sensitivity audit. Copy only a simulated source in real receiver noise."""
import csv
import numpy as np
from get import HERE, PULSES
from volts import W,L,contrast,mimic,align

def trial(i,lag=480):
    rng = np.random.default_rng(90760+i)
    v,*_ = align(i)
    p = (np.abs(v[0])**2).reshape(24,-1,512).mean(axis=-1)
    back = (np.abs(v[1:])**2).mean(axis=(0,2))[:,None]
    envelope = np.repeat(np.sqrt(np.maximum(0,p-back)/2),512,axis=1)
    limit = max(contrast(x)[lag-L[0]] for x in v[17:])
    for j,x in enumerate(v[1:17]):
        source = envelope*(rng.normal(size=x.shape)+1j*rng.normal(size=x.shape)).astype('complex64')
        for alpha in (0,.05,.1,.2,.4):
            y = x + mimic(source,lag,alpha)
            score = contrast(y)
            yield [i,j,alpha,float(np.mean(envelope**2)*2/np.mean(back)),score[lag-L[0]],
                   limit,int(L[score.argmax()])]

if __name__=='__main__':
    with (HERE/'dilution.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['burst','trial','copy_amplitude','modeled_power_fraction','score','max_16_off','own_best'])
        for i in PULSES:
            writer.writerows(trial(i))
