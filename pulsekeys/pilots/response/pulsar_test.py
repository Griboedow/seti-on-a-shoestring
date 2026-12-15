"""Run the four-pulse response pilot. Only Python 3 and NumPy are required."""
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPEATS = 64
PERIOD = 32


def model(e,phase):
    n = len(e)//PERIOD - 1
    idx = phase + np.arange(n*PERIOD).reshape(n,8,4)
    q = e[idx]
    key = np.sign((q[:,:,1]-q[:,:,0])*(q[:,:,3]-q[:,:,2]))
    return idx[:,:,3], key


def scores(d, m, lags):
    idx, key = m
    # A lag shifts the response stream relative to the challenge stream.
    y = d[(idx[None,...]+lags[:,None,None]) % len(d)] * key[None,...]
    odd, even = y[:,:,::2].sum(-1), y[:,:,1::2].sum(-1)
    numerator = (odd*even).sum(-1)
    scale = np.sqrt((odd*odd).sum(-1)*(even*even).sum(-1))
    return numerator / np.maximum(scale,1e-20), ((odd*even)>0).sum(-1)


def evaluate(d, family, n, lags):
    # The split is at a multiple of 32 rotations. Search 32 phase offsets
    # using the first half, then lock that offset before scoring the rest.
    fit, test = family
    d = np.clip(d,-4.,4.)
    phase = int(np.argmax([scores(d[:n],m,np.array([0]))[0][0] for m in fit]))
    stats, matches = scores(d[n:], test[phase], lags)
    return phase, stats[0], matches[0], (stats>=stats[0]-1e-12).mean()


def signals(e,d,n,seed):
    rng = np.random.RandomState(seed)
    family = [[model(x,j) for j in range(PERIOD)] for x in (e[:n], e[n:])]
    phase, score, matches, p = evaluate(d,family,n,np.arange(n))
    print('  fit offset %d, held-out sign matches %d/%d, score %.5f, shift p %.5f, two-source adjusted p %.5f'
          %(phase,matches,n//PERIOD-1,score,p,min(1.,2*p)))
    # Full circular-shift null above. For power trials use the zero shift
    # and a random draw of 199 other distinct shifts, or all if shorter.
    for amp in (0.25,0.5,1.0):
        hits = [0,0]
        for _ in range(REPEATS):
            offset = rng.randint(PERIOD)
            perturbed = [d.copy(),d.copy()]
            for h in (0,1):
                idx,key = family[h][offset]
                b = rng.choice([-1,1],(len(idx),1))
                perturbed[0][h*n+idx] += b*key*amp
                # A matched-amplitude injection with an unrelated key.
                fake = rng.choice([-1,1],key.shape)
                perturbed[1][h*n+idx] += b*fake*amp
            shifts = np.r_[0,rng.choice(np.arange(1,n),min(n-1,199),replace=False)]
            for j in (0,1):
                result = evaluate(perturbed[j],family,n,shifts)
                hits[j] += 2*result[-1]<=0.05
        print('  injected %.2f sigma, detections at adjusted 0.05: linked %d/%d, scrambled %d/%d'%(amp,hits[0],REPEATS,hits[1],REPEATS))


def main():
    with np.load(HERE/'windows.npz',allow_pickle=False) as data:
        for i,k in enumerate(sorted(data.files)):
            a = data[k]
            n = len(a)//(2*PERIOD)*PERIOD
            on,base,early,late = a[:2*n].T
            e = on-base
            d = early-late
            m = np.median(d[:n])
            rms = 1.4826*np.median(np.abs(d[:n]-m))
            print('%s: available %d, used span %d rotations, training/validation %d each, robust sigma %.8g'
                  %(k,len(a),2*n,n,rms))
            signals(e,(d-m)/rms,n,20261215+i)


if __name__=='__main__':
    main()
