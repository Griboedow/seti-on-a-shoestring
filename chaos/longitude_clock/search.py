"""All non-circular equal-phase pairs and cyclic alignment of folded shapes."""
import numpy as np
from scipy import fft
from scipy.sparse import csr_matrix
from measure import N, STAGES

P = np.arange(16, 129)
M = np.array([sum(N - d for d in range(p, N, p)) for p in P])
WEIGHTS = csr_matrix(((np.arange(1, N)[None] % P[:, None]) == 0) / np.sqrt(M[:, None]))
TOL = 1e-10
REPS = 999


def robust(x):
    delta = x - np.median(x, axis=-1, keepdims=True)
    limit = np.maximum(1., 2 * 1.4826 * np.median(np.abs(delta), axis=-1, keepdims=True))
    z = np.clip(delta, -limit, limit)
    z -= z.mean(axis=-1, keepdims=True)
    norm = np.sqrt(np.mean(z**2, axis=-1, keepdims=True))
    return z / np.where(norm > 0, norm, 1)


def all_scores(z):
    # The zero padding prevents wraparound. Only lags 1 to N-1 enter the sum.
    width = fft.next_fast_len(2 * N - 1, real=True)
    f = fft.rfft(z.reshape(-1, N), n=width, workers=1)
    a = fft.irfft(f.real**2 + f.imag**2, n=width, workers=1)[:, 1:N]
    return (WEIGHTS @ a.T).T.reshape(*z.shape[:-1], len(P))


def fold(z, p):
    whole, tail = divmod(N, p)
    u = z[..., :whole*p].reshape(*z.shape[:-1], whole, p).sum(axis=-2)
    if tail:
        u[..., :tail] += z[..., -tail:]
    profile = u / (whole + (np.arange(p) < tail))
    profile -= profile.mean(axis=-1, keepdims=True)
    length = np.linalg.norm(profile, axis=-1, keepdims=True)
    profile /= np.where(length > 1e-12, length, 1.)
    # Every permutation preserves the RMS. Use the actual sum for flat channels.
    score = ((u**2).sum(axis=-1) - (z**2).sum(axis=-1)) / (2 * np.sqrt(M[p-16]))
    return profile, score


def match(shape_a, shape_b):
    f = fft.rfft(shape_b, workers=1)
    f *= fft.rfft(shape_a, workers=1).conj()
    return fft.irfft(f, n=shape_a.shape[-1], workers=1).min(axis=-2)


def winner(v):
    return int(np.flatnonzero(v >= v.max() - TOL)[0])


def rank(ref, obs):
    return (1 + (ref >= obs - TOL).sum(axis=0)) / (len(ref) + 1)


def shuffles(j, local):
    if local:
        rng = np.random.default_rng([47281, j])
        group = np.arange(N).reshape(10, 13, 10)
        return np.stack([np.concatenate([g[rng.permutation(13)].ravel() for g in group])
                         for _ in range(REPS)])
    rng = np.random.default_rng([32631, 0, j])
    parts = np.split(np.arange(N), np.arange(8, N, 8))
    return np.stack([np.concatenate([parts[i] for i in rng.permutation(len(parts))])
                     for _ in range(REPS)])


def batches(z, ids):
    for start in range(0, REPS, 125):
        yield z[:, ids[start:start+125]].transpose(1, 0, 2)


def joint_permuted(z, ids):
    return np.concatenate([all_scores(v).min(axis=1) for v in batches(z, ids)])


def background(off, perms):
    z = robust(off)
    values = all_scores(z).min(axis=1)
    ranks = np.stack([rank(joint_permuted(v, ix), score)
                      for v, ix, score in zip(z, perms, values, strict=True)])
    return values, ranks


def inspect(x, perms, control):
    z = robust(x)
    scores = all_scores(z)
    joint = scores.min(axis=1)
    k = winner(joint[0])
    p = int(P[k])
    a, _ = fold(z[0], p)
    aliases = np.flatnonzero(((P % p == 0) | (p % P == 0)) & (P != p))
    later = joint[1:].sum(axis=0)
    alias = int(aliases[winner(later[aliases])]) if len(aliases) else None
    gap = float(later[k] - later[alias]) if alias is not None else None
    better = gap is None or gap > TOL
    veto = bool((control[1][:, k] <= 0.01).sum() >= 2)
    report = dict(period=p, alias=int(P[alias]) if alias is not None else None,
                  alias_margin=gap, alias_ok=better, control_veto=veto)
    for j, stage in enumerate(STAGES):
        report[f"best_{stage}"] = int(P[winner(joint[j])])
        report[f"score_{stage}"] = float(joint[j, k])
        report[f"control_{stage}"] = float(control[1][j, k])
        if j == 0:
            ref = joint_permuted(z[j], perms[j]).max(axis=1)
        else:
            profile, _ = fold(z[j], p)
            obs = match(a, profile)
            sh = winner(obs)
            matched = []
            for v in batches(z[j], perms[j]):
                shapes, s = fold(v, p)
                matched.append(np.stack([s.min(axis=1), match(a, shapes).max(axis=1)]))
            ref, aligned = np.concatenate(matched, axis=1)
            report[f"shift_{stage}"] = sh
            report[f"similarity_{stage}"] = float(obs[sh])
            report[f"shape_rank_{stage}"] = float(rank(aligned, obs[sh]))
        report[f"rank_{stage}"] = float(rank(ref, joint[j, k]))
    report["ranks_ok"] = all(report[f"rank_{s}"] <= 0.01 for s in STAGES)
    report["clock"] = report["ranks_ok"] and better and not veto
    report["shape"] = report["clock"] and all(report[f"shape_rank_{s}"] <= 0.01 for s in "BC")
    return report, scores
