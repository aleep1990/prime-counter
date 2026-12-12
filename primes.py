#!/usr/bin/env python3
"""Fast prime counting pi(x) in pure Python (standard library only).

Two methods:

* ``pi_sieve``  -- odd-only sieve of Eratosthenes over a ``bytearray``,
  marking composites with slice assignment so the inner loops run in C.
  Simple and quick for x up to about 10**8, but needs x/2 bytes of RAM.

* ``pi_lehmer`` -- Lehmer's prime-counting algorithm.  It never sieves
  anywhere near x: it combines a small sieve table (up to x**(2/3))
  with the partial sieve function phi(x, a) to count primes
  combinatorially, in roughly O(x**(2/3)) time.  This is what makes
  pi(10**11) and pi(10**12) feasible in pure Python.

Usage:
    python3 primes.py 1000000000
    python3 primes.py 1000000000000 --method lehmer
    python3 primes.py 10000000 --method sieve
"""

import argparse
import math
import sys
import time

# ---------------------------------------------------------------- sieve


def _odd_sieve(limit):
    """Sieve of Eratosthenes storing odd numbers only.

    Returns a bytearray ``s`` where ``s[i]`` is 1 iff ``2*i + 1`` is
    prime, for ``2*i + 1 <= limit``.  Composites are cleared with slice
    assignment, which runs at C speed.
    """
    size = (limit + 1) // 2
    sieve = bytearray(b"\x01") * size
    if size:
        sieve[0] = 0  # 1 is not prime
    for i in range(3, math.isqrt(limit) + 1, 2):
        if sieve[i // 2]:
            start = (i * i) // 2
            sieve[start::i] = b"\x00" * ((size - 1 - start) // i + 1)
    return sieve


def pi_sieve(x):
    """pi(x) by direct sieving.  Memory use is about x/2 bytes."""
    if x < 2:
        return 0
    # sieve counts the odd primes; add 1 for the prime 2.
    return 1 + sum(_odd_sieve(x))


# --------------------------------------------------------------- Lehmer

# phi(x, s) for the first six primes is periodic with period
# 2*3*5*7*11*13 = 30030, so small s is answered from a table instead
# of recursing all the way down.
_SMALL_PRIMES = (2, 3, 5, 7, 11, 13)
_PRIMORIAL = 2 * 3 * 5 * 7 * 11 * 13  # 30030


def _build_phi_table():
    """table[s][r] = phi(r, s) for s <= 6 and r < 30030."""
    table = []
    for s in range(len(_SMALL_PRIMES) + 1):
        row = [0] * _PRIMORIAL
        count = 0
        for r in range(_PRIMORIAL):
            if r and all(r % p for p in _SMALL_PRIMES[:s]):
                count += 1
            row[r] = count
        table.append(row)
    return table


_PHI_TABLE = _build_phi_table()
_PHI_PERIOD = [_PHI_TABLE[s][_PRIMORIAL - 1] + (1 if s == 0 else 0)
               for s in range(len(_SMALL_PRIMES) + 1)]
# phi(30030, s): the count over one full period.  For s >= 1 the number
# 30030 itself is divisible by every small prime, so the table value at
# 30029 already equals the full-period count; for s == 0 it is 30030.
_PHI_PERIOD[0] = _PRIMORIAL


class _Lehmer:
    """Lehmer prime counter with a sieve table sized to the query."""

    def __init__(self, x):
        # pi values up to x**(2/3) are answered by table lookup; larger
        # arguments recurse.  The table also supplies the prime list.
        limit = int(x ** (2.0 / 3.0)) + 1
        sieve = _odd_sieve(limit)
        self.limit = limit
        self.primes = [2] + [2 * i + 1 for i in range(1, len(sieve))
                             if sieve[i]]
        # pi_small[n] = pi(n) for n <= limit, built from the sieve.
        pi_small = [0] * (limit + 1)
        count = 0
        primes_set = set(self.primes)
        for n in range(limit + 1):
            if n in primes_set:
                count += 1
            pi_small[n] = count
        self.pi_small = pi_small
        self._phi_cache = {}

    def _phi(self, x, s):
        """Count numbers <= x coprime to the first s primes."""
        if s <= len(_SMALL_PRIMES):
            return ((x // _PRIMORIAL) * _PHI_PERIOD[s]
                    + _PHI_TABLE[s][x % _PRIMORIAL])
        if self.primes[s - 1] >= x:
            return 1
        if x <= self.limit:
            key = (x, s)
            cached = self._phi_cache.get(key)
            if cached is not None:
                return cached
            result = self._phi(x, s - 1) - self._phi(x // self.primes[s - 1],
                                                      s - 1)
            self._phi_cache[key] = result
            return result
        return self._phi(x, s - 1) - self._phi(x // self.primes[s - 1],
                                                s - 1)

    def pi(self, x):
        if x < self.limit:
            return self.pi_small[x]
        a = self.pi(int(x ** 0.25))
        b = self.pi(math.isqrt(x))
        c = self.pi(int(round(x ** (1.0 / 3.0))))
        total = self._phi(x, a) + (b + a - 2) * (b - a + 1) // 2
        for i in range(a, b):
            w = x // self.primes[i]
            total -= self.pi(w)
            if i < c:
                b_w = self.pi(math.isqrt(w))
                for j in range(i, b_w):
                    total -= self.pi(w // self.primes[j]) - j
        return total


def pi_lehmer(x):
    """pi(x) by Lehmer's algorithm; practical up to 10**12 and beyond."""
    if x < 2:
        return 0
    return _Lehmer(x).pi(x)


# ------------------------------------------------------------------ API

AUTO_SIEVE_LIMIT = 10_000_000


def pi(x, method="auto"):
    """pi(x) with method 'sieve', 'lehmer', or 'auto' (default).

    'auto' sieves small inputs directly and switches to Lehmer above
    AUTO_SIEVE_LIMIT, where the sieve's memory and time stop paying off.
    """
    if method == "sieve":
        return pi_sieve(x)
    if method == "lehmer":
        return pi_lehmer(x)
    if method == "auto":
        return pi_sieve(x) if x <= AUTO_SIEVE_LIMIT else pi_lehmer(x)
    raise ValueError(f"unknown method: {method!r}")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Count primes <= x, i.e. compute pi(x).")
    parser.add_argument("x", type=int, help="upper bound (inclusive)")
    parser.add_argument("--method", choices=("auto", "sieve", "lehmer"),
                        default="auto",
                        help="counting method (default: auto)")
    args = parser.parse_args(argv)
    if args.x < 0:
        parser.error("x must be non-negative")
    method = args.method
    if method == "auto":
        method = "sieve" if args.x <= AUTO_SIEVE_LIMIT else "lehmer"
    start = time.perf_counter()
    result = pi(args.x, method)
    elapsed = time.perf_counter() - start
    print(f"pi({args.x}) = {result} ({method}, {elapsed:.3f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
