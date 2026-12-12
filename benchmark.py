#!/usr/bin/env python3
"""Benchmark both pi(x) methods against the known values (OEIS A006880).

    python3 benchmark.py              # sieve to 10**8, Lehmer to 10**11
    python3 benchmark.py --include-12 # also Lehmer pi(10**12), ~40 s
                                       # on the reference VM
"""

import argparse
import time

from primes import pi_lehmer, pi_sieve

KNOWN = {
    10_000_000: 664_579,
    100_000_000: 5_761_455,
    1_000_000_000: 50_847_534,
    10_000_000_000: 455_052_511,
    100_000_000_000: 4_118_054_813,
    1_000_000_000_000: 37_607_912_018,
}


def measure(label, func, x):
    start = time.perf_counter()
    result = func(x)
    elapsed = time.perf_counter() - start
    status = "ok" if result == KNOWN[x] else f"WRONG, expected {KNOWN[x]}"
    print(f"{label:>7}  pi(10^{len(str(x)) - 1:<2}) = {result:>13,}  "
          f"{elapsed:8.3f} s  [{status}]")
    return elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--include-12", action="store_true",
                        help="also measure Lehmer pi(10**12)")
    args = parser.parse_args()

    for x in (10_000_000, 100_000_000):
        measure("sieve", pi_sieve, x)
    lehmer_xs = [1_000_000_000, 10_000_000_000, 100_000_000_000]
    if args.include_12:
        lehmer_xs.append(1_000_000_000_000)
    for x in lehmer_xs:
        measure("lehmer", pi_lehmer, x)


if __name__ == "__main__":
    main()
