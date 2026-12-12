# Prime Counter

Computes **π(x)** — the number of primes ≤ x — in pure Python (standard
library only), two ways: an odd-only sieve of Eratosthenes for small x,
and Lehmer's prime-counting algorithm for large x. It verifies
π(10¹²) = 37,607,912,018 on a small shared VM without ever sieving
anywhere near 10¹².

## Quick start

```bash
python3 primes.py 1000000                     # auto: sieve
python3 primes.py 1000000000                  # auto: Lehmer
python3 primes.py 100000000 --method sieve
python3 primes.py 1000000000000 --method lehmer

python3 benchmark.py              # sieve to 10^8, Lehmer to 10^11
python3 benchmark.py --include-12 # also Lehmer pi(10^12)
python3 -m unittest discover -s tests
```

Output:

```
pi(1000000000) = 50847534 (lehmer, 0.160 s)
```

## Using it as a library

```python
from primes import pi, pi_sieve, pi_lehmer

pi(1_000_000)          # 78498 (auto picks the sieve)
pi(10**11)             # 4118054813 (auto picks Lehmer)
pi_sieve(10**8)        # 5761455
pi_lehmer(10**10)      # 455052511
```

## How it works

### Sieve

Only odd numbers are stored, one byte each in a `bytearray`, so index
`i` represents `2*i + 1` and memory is x/2 bytes. Marking the multiples
of each prime is a single slice assignment
(`sieve[start::i] = b"\x00" * count`), which runs at C speed — the
Python-level loop only visits primes up to √x. That makes π(10⁸) a
half-second job, but the approach cannot scale: π(10¹²) would need
500 GB of RAM and hours of marking.

### Lehmer's algorithm

Lehmer (1959) counts primes combinatorially instead of enumerating
them. With `a = π(x^1/4)`, `b = π(√x)`, `c = π(x^1/3)`:

```
π(x) = φ(x, a) + (b + a − 2)(b − a + 1)/2
       − Σ_{i=a}^{b−1} π(x / p_i)
       − Σ_{i=a}^{c−1} Σ_{j=i}^{π(√(x/p_i))−1} (π(x / (p_i·p_j)) − j)
```

where `p_i` is the i-th prime (0-based here) and `φ(x, s)` counts the
integers ≤ x that are coprime to the first `s` primes. Everything the
formula needs comes from a sieve table only up to x^(2/3) — for
x = 10¹² that is a 10⁸-entry table, not 10¹² — plus recursion for the
larger `π(·)` arguments. Overall complexity is roughly O(x^(2/3)).

Two implementation details carry most of the speed:

- **φ(x, s) for small s is table-driven.** For the first six primes
  (2·3·5·7·11·13 = 30030) φ is periodic with period 30030, so
  `φ(x, s) = (x // 30030)·φ(30030, s) + φ(x mod 30030, s)` with the
  second term precomputed. The recursion
  `φ(x, s) = φ(x, s−1) − φ(x/p_s, s−1)` therefore only runs for s > 6,
  and results for x inside the sieve table are memoised.
- **π lookups are O(1)** inside the table via a prefix-count array, so
  the double sum is mostly arithmetic, not searching.

### Which method when

`auto` sieves up to 10⁷ (a few hundredths of a second, ~5 MB) and uses
Lehmer above that. In truth Lehmer is already faster at 10⁸ and the
gap only widens — the sieve's remaining virtues are simplicity and
that it also *lists* the primes, which Lehmer never does. If you need
the primes themselves, sieve; if you only need the count, Lehmer.

## Measured performance

Python 3.12.3 on a small shared VM (~1.5 effective CPUs). Every result
was checked against the known values of π(10^k) (OEIS A006880) in the
same run. Shared hardware is noisy — π(10¹²) measured between 26 s and
40 s across runs — so treat these as one honest sample, not a promise.

| method | x     | π(x)           | time (s) |
|--------|-------|----------------|---------:|
| sieve  | 10⁷   | 664,579        |    0.042 |
| sieve  | 10⁸   | 5,761,455      |    0.524 |
| Lehmer | 10⁹   | 50,847,534     |    0.160 |
| Lehmer | 10¹⁰  | 455,052,511    |    0.854 |
| Lehmer | 10¹¹  | 4,118,054,813  |    5.446 |
| Lehmer | 10¹²  | 37,607,912,018 |   25.829 |

Notes:

- Each factor of 10 in x multiplies Lehmer's runtime by roughly
  5–6×, close to the theoretical 10^(2/3) ≈ 4.6× plus table-building
  overhead. Extrapolating, π(10¹³) would take a few minutes here;
  that is the practical ceiling for this pure-Python implementation.
  Serious π(x) records use Deleglise–Rivat / Gourdon algorithms in C.
- The sieve at 10⁸ already needs a 50 MB bytearray; at 10⁹ it would
  need 500 MB, which is why the benchmark stops sieving at 10⁸ even
  though Lehmer answers π(10⁹) faster than the sieve answers π(10⁸).

## Tests

```bash
python3 -m unittest discover -s tests
```

7 tests (~2 s): known π values verified by running — sieve up to
10⁸, Lehmer up to 10¹⁰ — sieve-vs-Lehmer agreement on a dozen inputs
up to 10⁷ (including primes and prime-adjacent values), edge cases
(x < 2, x = 2, 3), and input validation. π(10¹¹) and π(10¹²) are
verified in `benchmark.py` instead, since at ~5 s and ~26–40 s they
are too slow for a unit-test suite.

## License

MIT — see [LICENSE](LICENSE).
