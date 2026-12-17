import itertools
import unittest
from collections import Counter
from random import Random

from mobius_periods import cycle_inventory, period_at


def oracle(p, m):
    a, b, c, d = m
    def step(x):
        top, bottom = (a, c) if x is None else (a*x+b, c*x+d)
        return (top*pow(bottom, -1, p)) % p if bottom % p else None
    remaining = set(range(p)) | {None}
    counts, periods = Counter(), {}
    while remaining:
        first = next(iter(remaining))
        x, path = first, []
        while x in remaining:
            remaining.remove(x)
            path.append(x)
            x = step(x)
        assert x == first
        counts[len(path)] += 1
        periods.update(dict.fromkeys(path, len(path)))
    return dict(counts), periods


class Check(unittest.TestCase):
    def verify(self, p, m):
        counts, periods = oracle(p, m)
        self.assertEqual(cycle_inventory(p, m), counts)
        for x, k in periods.items():
            self.assertEqual(period_at(p, m, x), k)

    def test_all_small_maps(self):
        for p in (2, 3, 5, 7):
            for m in itertools.product(range(p), repeat=4):
                a, b, c, d = m
                if (a*d-b*c) % p:
                    self.verify(p, m)

    def test_larger_signed(self):
        rng = Random(917)
        for p in (11, 13, 17, 23, 37, 71, 101):
            for _ in range(32):
                m = [rng.randrange(-5*p, 5*p) for _ in range(4)]
                a, b, c, d = m
                if (a*d-b*c) % p:
                    self.verify(p, m)

    def test_large_translation(self):
        p = 1000003
        self.assertEqual(cycle_inventory(p, [1, 12, 0, 1]), {1: 1, p: 1})

    def test_scalar(self):
        self.assertEqual(cycle_inventory(11, (3, 0, 0, 3)), {1: 12})

    def test_invalid(self):
        for p in (-2, 0, 1, 4, 9, 3.2, True):
            with self.assertRaises(ValueError):
                cycle_inventory(p, (1, 0, 0, 1))
        for m in ((1, 2, 2, 4), (1, 0, 0), (1, 0, 0, 2.2)):
            with self.assertRaises(ValueError):
                cycle_inventory(7, m)
        with self.assertRaises(ValueError):
            period_at(5, (1, 1, 1, 2), 0.5)
