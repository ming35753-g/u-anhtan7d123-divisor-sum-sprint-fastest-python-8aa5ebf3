"""Differential tests: sigma() against brute force and known values.

Run: PYTHONDONTWRITEBYTECODE=1 python3 -m pytest tests/ -q
(or plain python3 tests/test_main.py)
"""

import importlib.util
import os
import random
import sys

_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "main.py")
_spec = importlib.util.spec_from_file_location("entry_main", _PATH)
entry = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(entry)


def brute_sigma(n):
    total = 0
    d = 1
    while d * d <= n:
        if n % d == 0:
            total += d
            if d * d != n:
                total += n // d
        d += 1
    return total


def test_small_range_exhaustive():
    cache = {}
    for n in range(2, 3000):
        assert entry.sigma(n, cache) == brute_sigma(n), n


def test_random_midrange():
    rng = random.Random(20261218)
    cache = {}
    for _ in range(300):
        n = rng.randrange(2, 5_000_000)
        assert entry.sigma(n, cache) == brute_sigma(n), n


def test_known_large_values():
    cache = {}
    known = {
        2: 3,
        12: 28,
        999999937: 999999938,                       # prime
        1000000016000000063: 1000000018000000080,   # 1000000007 * 1000000009
        2 ** 61: 4611686018427387903,
        720720: 3249792,
        2 ** 62 - 1: 6148914702689763328,
        2 ** 62 - 57: 2 ** 62 - 56,                 # largest prime in range
        561: 1 + 3 + 11 + 17 + 33 + 51 + 187 + 561,  # Carmichael
        2047: (1 + 23) * (1 + 89),                  # strong pseudoprime base 2
        3215031751: (1 + 151) * (1 + 751) * (1 + 28351),
        999999937 ** 2: 1 + 999999937 + 999999937 ** 2,
        1009 ** 4: sum(1009 ** i for i in range(5)),
        3 ** 39: (3 ** 40 - 1) // 2,
    }
    for n, want in known.items():
        assert entry.sigma(n, cache) == want, n


def test_prime_powers_and_squares():
    cache = {}
    for p in (101, 1009, 65537, 999999937, 2147483647):
        assert entry.sigma(p * p, cache) == 1 + p + p * p
    for p in (101, 1009, 999983):
        assert entry.sigma(p ** 3, cache) == 1 + p + p * p + p ** 3
    # Square of a semiprime: exponents double.
    n = (1009 * 1013) ** 2
    want = (1 + 1009 + 1009 ** 2) * (1 + 1013 + 1013 ** 2)
    assert entry.sigma(n, cache) == want


def test_close_prime_product():
    # Two primes 18 apart near 2^31: Fermat path / Pollard must agree
    # with the closed form.
    p, q = 2147483647, 2147483629
    assert entry.sigma(p * q, {}) == (1 + p) * (1 + q)


if __name__ == "__main__":
    test_small_range_exhaustive()
    test_random_midrange()
    test_known_large_values()
    test_prime_powers_and_squares()
    test_close_prime_product()
    print("all tests passed")
    sys.exit(0)
