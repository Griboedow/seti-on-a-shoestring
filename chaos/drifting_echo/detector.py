"""Find a rotating correlation axis, then fit a clock to the demodulated signs."""
import numpy as np
from scipy.fft import fft, fftfreq

DT = 1024/2929687.5
D = np.arange(4, 33)
K = 8
W = (16, 32, 64)
NFFT = 4096
FREQ = fftfreq(NFFT, 2*K*DT)
INDICES = np.flatnonzero((abs(FREQ) >= .20) & (abs(FREQ) <= 10))
SHIFT = 2
AMPLITUDES = np.arange(0., 1.601, .05)


def lag_stream(x, d, p):
    keep = slice(None) if p == 2 else slice(p, p+1)
    half = x[keep].astype(complex)
    now = half[:, D[-1]:]
    earlier = half[:, D[-1]-d:-d]
    n = now.shape[1]//K
    z = (now*earlier.conj()).sum(axis=0)[:n*K]
    power = (abs(now)**2+abs(earlier)**2).sum(axis=0)[:n*K]/2
    # Prevent a single bright burst from setting the global lag axis.
    norm = np.maximum(power.reshape(n, K).mean(axis=1), 1.e-30)
    return z.reshape(n, K)/norm[:, None]


def peak(x, fixed=None):
    """Spectral search on 8-sample mean lag products. No symbol-length search."""
    if fixed is None:
        delays, pols, ii = D, (0, 1, 2), INDICES
    else:
        d, p, k = fixed
        delays, pols = [d], [p]
        ii = INDICES[abs(INDICES-k) <= SHIFT]
    pairs = [(int(d), int(p)) for d in delays for p in pols]
    z = np.stack([lag_stream(x, d, p).mean(axis=1) for d, p in pairs])
    z -= z.mean(axis=1, keepdims=True)
    spec = fft(z**2, n=NFFT, axis=1)[:, ii]
    scale = np.maximum((abs(z)**2).sum(axis=1), 1.e-30)
    r = abs(spec)/scale[:, None]
    row, col = np.unravel_index(r.argmax(), r.shape)
    d, p = pairs[row]
    k = int(ii[col])
    return dict(delay=d, pol=p, index=k, hz=float(FREQ[k]),
                score=float(r[row, col]), angle=float(np.angle(spec[row, col])/2))


def rotate(x, choice, correct=True):
    a = lag_stream(x, choice["delay"], choice["pol"])
    a -= a.mean()
    # The FFT of group means uses the first group center as time zero.
    t = (np.arange(a.size)-(K-1)/2)*DT
    if correct:
        angle = choice["angle"]+2*np.pi*choice["hz"]*t
    else:
        angle = np.angle(np.mean(a.mean(axis=1)**2))/2
    return a.ravel()*np.exp(-1j*angle)


def split(a, width, offset):
    y = a[offset:]
    return y[:len(y)//width*width].reshape(-1, width)


def likelihood(u, fixed_width=None):
    """Symmetric two-mean Gaussian likelihood gain per lag sample."""
    # A common variance estimate for all widths. The quadrature is a noise proxy.
    variance = np.mean(split(u.imag, 16, 0).sum(axis=1)**2)/16
    x = u.real/np.sqrt(max(variance, 1e-30))
    best = None
    for w in W if fixed_width is None else [fixed_width]:
        for origin in range(0, w, w//8):
            sums = split(x, w, origin).sum(axis=1)
            y = AMPLITUDES[:, None]*sums
            evidence = np.mean(np.logaddexp(y, -y)-np.log(2.), axis=1)/w-AMPLITUDES**2/2
            j = int(np.argmax(evidence))
            if best is not None and best["gain"] >= evidence[j]:
                continue
            positive = sums >= 0
            best = dict(width=w, origin=origin, gain=float(evidence[j]),
                        mu=float(AMPLITUDES[j]), positive=float(positive.mean()),
                        changes=float(np.mean(np.diff(positive))), n=len(sums))
    return best


def analyze(x, fixed=None):
    choice = peak(x, None if fixed is None else fixed[:3])
    z = rotate(x, choice)
    result = likelihood(z, None if fixed is None else fixed[3])
    low = z.reshape(-1, K).mean(axis=1)
    coherent = abs(low.mean())/np.sqrt(np.mean(abs(low)**2)+1.e-30)
    return dict(**choice, **result, stationary=float(coherent))


def configuration(r):
    return [int(r[k]) for k in ("delay", "pol", "index", "width")]
