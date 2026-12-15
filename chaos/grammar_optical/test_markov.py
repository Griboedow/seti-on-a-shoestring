"""Independent small-path enumeration and transition invariants for markov.py."""
from collections import Counter, defaultdict
from itertools import product
import unittest

import numpy as np

from markov import _weights, sample


def key(word):
    return word[0], word[-1], tuple(sorted(zip(word, word[1:])))


def last_exits(word, k):
    parent = list(range(k))
    for i, j in zip(word, word[1:]):
        if i != word[-1]:
            parent[i] = j
    return tuple(parent)


class Markov(unittest.TestCase):
    def test_exact_tree_proportions(self):
        for k, length in ((2, 8), (3, 7), (4, 5)):
            groups = defaultdict(Counter)
            for x in product(range(k), repeat=length):
                groups[key(x)][last_exits(x, k)] += 1
            for (_, end, edges), observed in groups.items():
                counts = np.zeros((k, k), dtype=int)
                for i, j in edges:
                    counts[i, j] += 1
                choices, weights = _weights(counts, end)
                self.assertEqual(set(map(tuple, choices)), set(observed))
                for row, w in zip(choices, weights):
                    self.assertEqual(int(w)*sum(observed.values()),
                                     observed[tuple(row)]*int(weights.sum()))

    def test_nonuniform_trees_uniform_paths(self):
        # The two possible parent trees correspond to two paths and one path.
        # Uniform tree selection would yield 1/4, 1/4, 1/2 for these strings.
        x = (1, 0, 1, 0, 1, 2, 0)
        expected = {y for y in product(range(3), repeat=len(x)) if key(y) == key(x)}
        self.assertEqual(len(expected), 3)
        draws = sample(np.array([x]), 3, 18000, np.random.default_rng(568))
        frequencies = Counter(map(tuple, draws[:, 0]))
        self.assertEqual(set(frequencies), expected)
        for n in frequencies.values():
            self.assertLess(abs(n-6000), 400)

    def test_preservation(self):
        rng = np.random.default_rng(764)
        for k in (2, 3, 4):
            x = rng.integers(0, k, size=(25, 64))
            x[0] = 0
            x[1] = k-1
            x[2] = np.arange(64) % 2
            x[3] = np.arange(64) >= 63  # the terminal symbol never exits
            x[4, -1] = x[4, 0]
            before = x.copy()
            draws = sample(x, k, 31, rng)
            np.testing.assert_array_equal(x, before)
            self.assertEqual(draws.shape, (31, 25, 64))
            for n, word in enumerate(x):
                expected = key(word)
                for path in draws[:, n]:
                    self.assertEqual(key(path), expected)

    def test_sizes_and_bounds(self):
        rng = np.random.default_rng(0)
        self.assertEqual(sample(np.empty((0, 64), int), 2, 8, rng).shape, (8, 0, 64))
        self.assertEqual(sample(np.ones((5, 1), int), 3, 0, rng).shape, (0, 5, 1))
        for bad in (np.array([[2]]), np.array([[-1]]), np.array([[.9]]), np.array([0, 1])):
            with self.assertRaises(ValueError):
                sample(bad, 2, 5, rng)


if __name__ == "__main__":
    unittest.main()
