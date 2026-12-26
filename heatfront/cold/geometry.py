"""Finite-beam lower bounds for the hypothetical 0.50 mJy fitted contribution."""
import csv
from math import comb, exp, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from astropy.constants import c, k_B, pc, sigma_sb

from forecast import contrast, LOS, TG, write

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "radio"))
from measure import Map


def moments(m):
    """Bounds for the sampled estimator's positive response on the continuous sky."""
    _, e,n = m.samples(m.x,m.y)
    beam = m.beam(e,n)
    b = beam - beam.mean()
    w = b/(b @ b)
    assert abs(w @ beam - 1) < 1e-10
    good = w>0
    p, e, n = w[good],e[good],n[good]
    # Drop all negative weights. Integral of B_i B_j is Omega/2 times a broader Gaussian.
    pairs = m.beam((e[:,None]-e)/sqrt(2),(n[:,None]-n)/sqrt(2))
    one = p.sum()
    two = p @ pairs @ p / 2
    # Cauchy-Schwarz and maximum of a Gaussian sum over an infinite pixel lattice.
    # Poisson summation gives positive Fourier coefficients, so a lattice node maximizes it.
    N = 32
    grid = np.mgrid[-N:N+1,-N:N+1].reshape(2,-1)
    min_scale = np.linalg.svd(m.pix,compute_uv=False).min()
    alpha = 8*log(2)*(min_scale/m.maj)**2
    assert 2*alpha*N**2>1
    tail = 4/alpha*exp(-alpha*N**2)
    lattice = np.sum(m.beam(*(m.pix @ grid))**2) + tail
    peak = sqrt((p @ p)*lattice)
    # Interpolate between first and second moments for q in [1,2].
    return peak, lambda q: one**(2-q)*two**(q-1)


def requirement(freq, omega, peak, moment, flux=0.5):
    # Differential Rayleigh-Jeans temperature integrated with the response, K sr.
    areaT = flux*1e-29 / (2*k_B.value*(freq*1e9/c.value)**2)
    terms = [areaT/peak]
    for n in range(2,5):
        terms.append(areaT**n / (omega*moment(n/(n-1)))**(n-1))
    net = sum(comb(4,n)*TG**(4-n)*val for n,val in enumerate(terms,1))
    power = 4*(16.28*pc.value)**2*sigma_sb.value*net
    mean = TG + areaT/(omega*moment(1))
    assert mean < 28
    return dict(mean_K=mean, W=power, fraction=power/LOS,
                S545=contrast(545,mean)*omega*moment(1)/peak*1e26,
                S353=contrast(353,mean)*omega*moment(1)/peak*1e26)


def calculate():
    rows, aux = [],[]
    with open("../radio/peaks.csv") as inp:
        for record in csv.DictReader(inp):
            name = record["map"]
            omega = float(record["major"])*float(record["minor"])*(pi/648000)**2*pi/(4*log(2))
            if Path("../radio/scratch/"+name+".fits").exists():
                peak,moment = moments(Map(name))
                one,two = moment(1),moment(2)
                aux.append(dict(map=name, peak=peak, one=one, two=two))
            else:
                with open("response.csv") as f:
                    data = next(row for row in csv.DictReader(f) if row["map"]==name)
                peak,one,two = (float(data[k]) for k in ("peak","one","two"))
            for freq in (3,4):
                for estimator,M,fn in [("sampled",peak,lambda q: one**(2-q)*two**(q-1)),
                                       ("continuous",1,lambda q: 2/q), ("pixel",1,lambda q: 1/q)]:
                    result = requirement(freq,omega,M,fn)
                    rows.append(dict(map=name, GHz=freq, kind=estimator, **result))
    if len(aux)==6:
        with open("response.csv","w") as f:
            writer=csv.DictWriter(f, fieldnames=aux[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(aux)
    write("geometry",rows)


if __name__=="__main__":
    calculate()
