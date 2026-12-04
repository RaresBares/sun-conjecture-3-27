#!/usr/bin/env python3
"""
Minimality check: every integer n with 25 < n < 62191 CAN be written as n = k + m
(k, m positive integers) such that 3*2^(phi(k)/2 + phi(m)/8) + 1 is prime.
Together with the main theorem this shows that 62191 is the smallest counterexample.

Method (Python standard library only):
  1. For each exponent e in the list below, prove that N = 3*2^e + 1 is prime with
     Proth's theorem: if N = h*2^e + 1 with h odd, h < 2^e, and a^((N-1)/2) = -1 (mod N)
     for some integer a, then N is prime.  (The few N with 3 >= 2^e are checked by trial division.)
  2. For each such e, find all pairs (k, m) with phi(k)/2 + phi(m)/8 = e, i.e.
     4*phi(k) + phi(m) = 8*e, and mark n = k + m as representable.
  3. Report every n in 2..LIMIT that was not marked.

The exponent list is taken from OEIS A002253 (all terms up to 34350).  Step 1 makes the
result independent of the OEIS: only the primality of the listed numbers is used.
Numbers n that are reported as "not marked" above 62191 are only CANDIDATE counterexamples,
because step 2 uses the listed exponents only.

usage: python3 check_minimality.py [LIMIT]      (default LIMIT = 70000; runs in a few minutes)
"""
import sys

LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 70000
EXPONENTS = [1, 2, 5, 6, 8, 12, 18, 30, 36, 41, 66, 189, 201, 209, 276, 353, 408, 438, 534,
             2208, 2816, 3168, 3189, 3912, 20909, 34350]


def proth_prime(e):
    """Return True only if 3*2^e + 1 is PROVEN prime."""
    N = 3 * 2 ** e + 1
    if 2 ** e <= 3:                                   # e = 1: N = 7, plain trial division
        return all(N % d for d in range(2, int(N ** 0.5) + 1))
    for a in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if pow(a, (N - 1) // 2, N) == N - 1:
            return True
    return False


def totients(n):
    phi = list(range(n + 1))
    for i in range(2, n + 1):
        if phi[i] == i:                               # i is prime
            for j in range(i, n + 1, i):
                phi[j] -= phi[j] // i
    return phi


def main():
    exps = [e for e in EXPONENTS if e <= LIMIT // 2]  # phi(k)/2 + phi(m)/8 < n/2
    for e in exps:
        assert proth_prime(e), "3*2^%d+1 not proven prime" % e
    print("Proth certificates found for all %d exponents: %s" % (len(exps), exps))

    phi = totients(LIMIT)
    by_value = {}                                     # totient value -> list of m with phi(m) = value
    for m in range(1, LIMIT + 1):
        by_value.setdefault(phi[m], []).append(m)

    marked = bytearray(LIMIT + 1)
    for e in exps:
        for k in range(1, LIMIT):
            rest = 8 * e - 4 * phi[k]                 # required value of phi(m)
            if rest <= 0:
                continue
            for m in by_value.get(rest, ()):
                if k + m > LIMIT:
                    break
                marked[k + m] = 1

    missing = [n for n in range(2, LIMIT + 1) if not marked[n]]
    print("n in 2..%d without a representation using the listed exponents:" % LIMIT)
    print(missing)
    small = [n for n in missing if n <= 25]
    large = [n for n in missing if n > 25]
    if large and large[0] == 62191:
        print("RESULT: every n with 25 < n < 62191 has a representation; "
              "62191 is the first n > 25 without one.")
    elif not large:
        print("RESULT: every n with 25 < n <= %d has a representation." % LIMIT)
    else:
        print("RESULT: first n > 25 without a representation from the list: %d" % large[0])
    return 0


if __name__ == "__main__":
    sys.exit(main())
