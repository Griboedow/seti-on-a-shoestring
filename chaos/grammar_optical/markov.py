"""Uniform conditional first-order paths, with endpoints fixed per chunk.

Each possible last-exit tree has weight equal to its number of edge choices.
The remaining destinations are uniformly permuted within each source row.
"""
from functools import lru_cache
from itertools import product

import numpy as np


@lru_cache(maxsize=32)
def _trees(k, visited, root):
    """Enumerate possible parent maps independent of transition multiplicities."""
    others = [i for i in visited if i != root]
    options = [[j for j in visited if j != i] for i in others]
    result = []
    for choices in product(*options):
        parent = list(range(k))
        for i, j in zip(others, choices):
            parent[i] = j
        for source in others:
            i = source
            for _ in others:
                i = parent[i]
            if i != root:
                break
        else:
            result.append(parent)
    return np.array(result, dtype=np.intp), np.array(others, dtype=np.intp)


def _weights(counts, end):
    k = len(counts)
    visited = tuple(int(i) for i in np.flatnonzero(counts.sum(1) + counts.sum(0)))
    parents, nonroot = _trees(k, visited, int(end))
    weights = counts[nonroot, parents[:, nonroot]].prod(axis=1, dtype=np.int64)
    keep = weights > 0
    return parents[keep], weights[keep]


def sample(chunks, k, n, rng):
    """Return n independent draws for each disjoint chunk, shape (n, chunks, length).

    The input is a 2-D integer array with symbols in [0,k) and k in {2,3,4}.
    The expected length is 64. Shorter arrays are useful for exhaustive tests.
    Each draw keeps the input endpoints and the full directed transition table.
    """
    x = np.asarray(chunks)
    if (k not in (2, 3, 4) or x.ndim != 2 or not x.shape[1] or n < 0
            or not np.issubdtype(x.dtype, np.integer) or np.any((x < 0) | (x >= k))):
        raise ValueError("Expected integer chunks with a nonempty symbol axis and valid alphabet")
    c, length = x.shape
    out = np.broadcast_to(x, (n, c, length)).astype(np.uint8, copy=True)
    if not n or not c or length == 1:
        return out
    # Size 64 suffices for the experiment. Cap the generalized input to keep
    # integer tree weights and their sums within signed 64-bit arithmetic.
    if length > 100000:
        raise ValueError("Chunks exceed the supported size")
    active = np.flatnonzero(np.any(x != x[:, :1], axis=1))
    if not len(active):
        return out
    x = x[active].astype(np.intp, copy=False)
    m = len(x)
    destinations = np.empty((m, n, length-1), dtype=np.uint8)
    offsets = np.empty((m, k), dtype=np.intp)
    for idx, row in enumerate(x):
        pair = k*row[:-1]+row[1:]
        counts = np.bincount(pair, minlength=k*k).reshape(k, k)
        parents, weights = _weights(counts, row[-1])
        cumulative = np.cumsum(weights)
        tickets = rng.integers(cumulative[-1], size=n)
        chosen = parents[np.searchsorted(cumulative, tickets, side="right")]
        pos = 0
        for i in range(k):
            offsets[idx, i] = pos
            values = np.repeat(np.arange(k, dtype=np.uint8), counts[i])
            size = len(values)
            if not size:
                continue
            block = destinations[idx, :, pos:pos+size]
            pos += size
            if i == row[-1]:
                block[:] = rng.permuted(np.broadcast_to(values, block.shape), axis=1)
            else:
                # Reserve one destination at the end of each nonroot row.
                # All other destinations, including duplicates, shuffle freely.
                table = np.empty((k, size), dtype=np.uint8)
                for target in np.flatnonzero(counts[i]):
                    last = np.searchsorted(values, target)
                    table[target] = values
                    table[target, last], table[target, -1] = values[-1], target
                block[:] = table[chosen[:, i]]
                if size > 1:
                    block[:, :-1] = rng.permuted(block[:, :-1], axis=1)
        assert pos == length-1
    # Traverse all independent paths in parallel.
    dest = destinations.reshape(m*n, length-1)
    pointer = offsets.repeat(n, axis=0)
    index = np.arange(m*n)
    paths = np.empty((length, m*n), dtype=np.uint8)
    paths[0] = x[:, 0].repeat(n)
    for j in range(1, length):
        state = paths[j-1]
        pos = pointer[index, state]
        paths[j] = dest[index, pos]
        pointer[index, state] = pos+1
    out[:, active, :] = paths.reshape(length, m, n).transpose(2, 1, 0)
    return out
