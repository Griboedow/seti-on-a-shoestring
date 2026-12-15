"""Two independent measurements of unresolved light curves."""
from itertools import permutations, product, combinations
import numpy as np
from scipy.spatial import cKDTree

TRACKS = ("horizon", "stream", "frame")
MODES = (1, 3, 6, 12, 0)
MIN_WORDS = 96
MIN_CHUNKS = 16


def dictionaries():
    perm = np.array(list(permutations(range(4))), dtype=int)
    proj = np.stack([np.argsort(np.delete(perm, i, axis=1), axis=1) for i in range(4)])
    triples = np.array(list(permutations(range(3))))
    inc = (proj[:, None] == triples[None, :, None]).all(axis=-1)
    groups = np.array([list(combinations(np.where(row)[0], 2)) for row in inc[0]])
    choices = groups[np.arange(6), np.array(list(product(range(6), repeat=6)))].reshape(-1, 12)
    for check in inc[1:]:
        choices = choices[(check[:, choices].sum(axis=-1) == 2).all(axis=0)]
    masks = np.zeros((len(choices), 24), dtype=bool)
    masks[np.arange(len(choices))[:, None], choices] = True
    assert len(masks) == 76
    return perm, inc, masks


PERM, PROJECT, MASK = dictionaries()


def histograms(data, pos):
    """Lehmer code for the four ranks in temporal order. Exclude all ties."""
    v = np.lib.stride_tricks.sliding_window_view(data, 4, axis=-1)
    rank = np.zeros(v.shape[:-1], dtype=int)
    ties = np.zeros_like(rank, bool)
    for i, weight in enumerate((6, 2, 1)):
        for j in range(i+1, 4):
            rank += (v[..., i] > v[..., j])*weight
            ties |= v[..., i] == v[..., j]
    phase = (pos[:, None]+np.arange(rank.shape[-1])) % 4
    code = rank+24*phase+96*np.arange(len(data))[:, None, None]
    return np.bincount(code[~ties], minlength=96*len(data)).reshape(len(data), 4, 24)


def bins(h, track):
    return h if track == "frame" else h.sum(axis=1, keepdims=True)


def choose(h, track):
    x = bins(h, track)[0]
    n = x.sum(axis=-1)
    if n.min() < MIN_WORDS:
        return None
    gain = (x/n[:, None]) @ MASK.T
    return int(np.unravel_index(gain.argmax(), gain.shape)[1])


def kl(p):
    return (p*np.log2(np.maximum(p, 1.e-30)*p.shape[-1])).sum(axis=-1)


def ordinal(h, track, idx):
    x = bins(h, track)
    n = x.sum(axis=-1)
    if n.min() < MIN_WORDS:
        return None
    prob = x/n[..., None]
    mask = MASK[idx]
    mass = prob @ mask
    phase = int(mass[0].argmax())
    p = prob[:2, phase]
    admitted = mass[:2, phase]
    elsewhere = (mass[:2].sum(axis=1)-admitted)/3 if track == "frame" else np.zeros(2)
    triple = kl(p @ PROJECT.transpose(0, 2, 1)).max()
    if np.min(admitted) == 0:
        inside = np.log2(12.)
    else:
        inside = kl(p[:, mask]/admitted[:, None]).max()
    sky = mass[2].max()
    alignment = (admitted-elsewhere).min()
    margin = min(admitted.min()-.65, admitted.min()-.62-max(0., sky-.50),
                 alignment-.10, .12-triple, .40-inside)
    return dict(margin=float(margin), phase=phase, words=int(n[0, phase]), pdc=float(admitted[0]),
                sap=float(admitted[1]), sky=float(sky), triple=float(triple), inside=float(inside),
                alignment=float(alignment))


def features(y):
    rms = max(float(np.sqrt(np.mean(y*y))), 1.e-20)
    x = np.clip(y/rms, -5., 5.)
    w = np.lib.stride_tricks.sliding_window_view(x, 21, axis=-1)
    return w[..., :5].reshape(-1, 5), w[..., [5, 20]].reshape(-1, 2)


class Map:
    def __init__(self, y):
        x, self.out = features(y)
        self.tree = cKDTree(x)
        self.coef = np.linalg.lstsq(np.column_stack((x, np.ones(len(x)))), self.out[:, 0], rcond=None)[0]

    def predict(self, y):
        x, actual = features(y)
        linear = x@self.coef[:-1]+self.coef[-1]
        forecast = self.out[self.tree.query(x, k=12)[1]].mean(axis=1)
        var = np.maximum(1.e-16, actual.var(axis=0))
        one, long = 1-((actual-forecast)**2).mean(axis=0)/var
        base = 1-np.mean((linear-actual[:, 0])**2)/var[0]
        if np.min(actual.var(axis=0)) < 1.e-16:
            return -1., 0., 0., 0.
        return min(one-.4, one-base-.06, one-long-.18), one, base, long


def horizon(train, test):
    pred = Map(train[0])
    rows = (pred.predict(test[0]), pred.predict(test[1]), Map(train[2]).predict(test[2]))
    out = {name+"_"+key: float(val) for name, row in zip(("pdc", "sap", "sky"), rows)
           for key, val in zip(("gap", "q1", "linear", "q16"), row)}
    out.update(margin=float(min(rows[0][0], rows[1][0])))
    return out


def evaluate(obs, track, rule, training=None, discover=False):
    if obs is None or len(obs[1]) < MIN_CHUNKS:
        return None
    y, pos, period = obs
    j = len(pos)//2 if discover else 0
    if track == "horizon":
        result = horizon(y[:, :j] if discover else training, y[:, j:])
        sky_ok = result["sky_gap"] < 0
    else:
        if discover:
            idx = choose(histograms(y[:, :j], pos[:j]), track)
            if idx is None:
                return None
            rule = dict(rule, mask=idx)
        result = ordinal(histograms(y[:, j:], pos[j:]), track, rule["mask"])
        if result is None:
            return None
        sky_ok = True
    agrees = abs(period/rule["period"]-1) <= .005
    return dict(status="usable", mode=rule["mode"], mask=rule.get("mask", -1),
                period=period, chunks=len(pos), agrees=agrees, **result,
                passed=bool(agrees and sky_ok and result["margin"] >= 0))


def learn(observations):
    chosen = {}
    for mode, obs in observations.items():
        if obs is None:
            continue
        for track in TRACKS:
            if not mode and track == "horizon":
                continue
            r = evaluate(obs, track, dict(mode=mode, period=obs[2]), discover=True)
            if r is not None and (track not in chosen or r["margin"] > chosen[track]["margin"]):
                chosen[track] = r
    return chosen
