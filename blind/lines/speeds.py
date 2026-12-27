"""Cross-fit models with assumed rotation different from the one used to generate them."""
import numpy as np
import pandas as pd
from fit import ROOT, Test, profile, table
from recovery import DRAWS, SEED, model, assess, KEYS


def make_test(night,speed):
    d = table(night,'primary')
    d.velocity *= speed/3.05
    return Test(d,'primary')


def main():
    profiles = {}
    base = {}
    signs = {}
    clean = {}
    for true in [3.05,3.50]:
        rng = np.random.default_rng(SEED)
        for tag,(night,mask) in zip(KEYS,[(11,'Fe'),(31,'Ni+Ti'),(31,'Ni'),(31,'Ti')]):
            k = (true,night)
            if k not in base:
                t = make_test(night,true)
                base[k] = t
                signs[k] = rng.choice([-1.,1.],size=(t.block.max()+1,DRAWS))[t.block]
            profiles[tag] = profile(base[k].d,mask)
            clean[true,tag] = model(base[k],profiles[tag][1],np.zeros((len(base[k].d),1)),'0')
    tests,calibration = [],[]
    for k in range(270,361,5):
        assumed = k/100
        methods = {11:make_test(11,assumed),31:make_test(31,assumed)}
        results = {}
        row = dict(speed=assumed)
        for tag in KEYS:
            night = 11 if tag=='train' else 31
            t = methods[night]
            n,A = profiles[tag]
            summary,_ = t.summary(night,tag,'speed',n,A)
            results[tag] = summary
            row.update({tag:summary['coefficient'],tag+'_error':summary['error'],
                        tag+'_sse':summary['base_sse'],tag+'_clean':t.solve(clean[3.05,tag])[0][0]})
        f = {tag:r['coefficient'] for tag,r in results.items()}
        z = {tag:r['z'] for tag,r in results.items()}
        test = results['test']
        row['gain'] = f['train']*(2*f['test']-f['train'])*test['projected_power']/test['base_sse']
        row['passed'] = assess(f,z)
        tests.append(row)
        if k not in [305,330,350]:
            continue
        for true in ([3.05,3.5] if k==305 else [3.05]):
            for strength in [0.,.1,.5]:
                f,z = {},{}
                for tag in KEYS:
                    night = 11 if tag=='train' else 31
                    g = (true,night)
                    y = model(base[g],profiles[tag][1],signs[g],strength)
                    estimate,err,_ = methods[night].solve(y)
                    f[tag] = estimate
                    z[tag] = estimate/err
                calibration.append(dict(generated=true,assumed=assumed,added=strength,
                    draws=DRAWS,passed=assess(f,z).sum(),train=np.median(f['train']),test=np.median(f['test'])))
    for key,rows in [('speeds',tests),('mismatch',calibration)]:
        d = pd.DataFrame(rows)
        d.to_csv(ROOT/(key+'.csv'),index=False,float_format='%.13g')
        print(d.round(5).to_string(index=False))


if __name__=='__main__':
    main()
