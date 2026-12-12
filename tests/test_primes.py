import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from primes import pi, pi_lehmer, pi_sieve

# Known values of pi(10**k), OEIS A006880.
KNOWN = {
    10: 4,
    100: 25,
    1_000: 168,
    100_000: 9_592,
    1_000_000: 78_498,
    10_000_000: 664_579,
    100_000_000: 5_761_455,
    1_000_000_000: 50_847_534,
    10_000_000_000: 455_052_511,
}


class TestEdgeCases(unittest.TestCase):
    def test_below_two(self):
        for method in ("sieve", "lehmer", "auto"):
            self.assertEqual(pi(0, method), 0)
            self.assertEqual(pi(1, method), 0)

    def test_first_primes(self):
        for method in ("sieve", "lehmer", "auto"):
            self.assertEqual(pi(2, method), 1)
            self.assertEqual(pi(3, method), 2)
            self.assertEqual(pi(4, method), 2)
            self.assertEqual(pi(5, method), 3)

    def test_unknown_method(self):
        with self.assertRaises(ValueError):
            pi(100, "guess")


class TestSieve(unittest.TestCase):
    def test_known_values(self):
        for x, expected in KNOWN.items():
            if x <= 100_000_000:  # sieve memory is x/2 bytes
                self.assertEqual(pi_sieve(x), expected, f"pi_sieve({x})")


class TestLehmer(unittest.TestCase):
    def test_known_values(self):
        # pi(10**11) and pi(10**12) are verified in benchmark.py;
        # at ~6 s and ~40 s on the reference VM they are too slow
        # for the unit-test suite.
        for x, expected in KNOWN.items():
            self.assertEqual(pi_lehmer(x), expected, f"pi_lehmer({x})")


class TestAgreement(unittest.TestCase):
    def test_sieve_vs_lehmer(self):
        for x in (2, 3, 10, 97, 100, 999, 1_000, 12_345, 100_000,
                  999_983, 1_000_000, 10_000_000):
            self.assertEqual(pi_sieve(x), pi_lehmer(x), f"x={x}")

    def test_auto_matches(self):
        for x in (10, 1_000_000, 100_000_000):
            self.assertEqual(pi(x), KNOWN[x], f"pi({x})")


if __name__ == "__main__":
    unittest.main()
