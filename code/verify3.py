#!/usr/bin/env python3
"""
Verification script #3 (Python standard library only; independent of verify1.py and verify2.py)
for the counterexample n = 62191 to the first assertion of Conjecture 3.27(ii) in
Z.-W. Sun, "Conjectures on representations involving primes" (arXiv:1211.1588):
  "Any integer n > 25 can be written as k + m (k, m positive integers) with
   3 * 2^(phi(k)/2 + phi(m)/8) + 1 prime."

For n = 62191 the script proves: for EVERY k in 1..n-1, with m = n-k, the exponent
e = phi(k)/2 + phi(m)/8 is either not an integer (then 3*2^e+1 is not an integer), or
N_e = 3*2^e + 1 is composite.  Compositeness of N_e is proven by
  (a) a common divisor g > 1 of N_e and the product of all primes below 10^6
      (N_e > 10^6, so N_e has a proper divisor), or
  (b) a failed Fermat test:  7^(N_e - 1) mod N_e != 1.
      Since N_e - 1 = 3*2^e, this power is 343^(2^e); it is computed by e modular squarings.
      The reduction modulo N_e uses 3*2^e = -1 (mod N_e) and is self-tested against pow().

usage: python3 verify3.py [nproc]      (default nproc = 8)
"""
import sys
import math
from multiprocessing import Pool

N_TARGET = 62191
PLIM = 10 ** 6
BASE = 7


def totients(n):
    phi = list(range(n + 1))
    for i in range(2, n + 1):
        if phi[i] == i:                               # i is prime
            for j in range(i, n + 1, i):
                phi[j] -= phi[j] // i
    return phi


def primorial(limit):
    """Product of all primes below limit."""
    sieve = bytearray([1]) * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, limit, i)))
    vals = [i for i in range(limit) if sieve[i]]
    while len(vals) > 1:                              # balanced product tree
        vals = [vals[i] * vals[i + 1] if i + 1 < len(vals) else vals[i]
                for i in range(0, len(vals), 2)]
    return vals[0]


def fermat(e):
    """Return BASE^(N-1) mod N for N = 3*2^e + 1."""
    N = 3 * (1 << e) + 1
    mask = (1 << e) - 1
    x = BASE ** 3 % N
    for _ in range(e):
        x = x * x
        # x = q*2^e + r and q = 3*q1 + s give x = r + s*2^e - q1 (mod N), because 3*2^e = -1 (mod N)
        q = x >> e
        r = x & mask
        q1, s = divmod(q, 3)
        x = r + (s << e) - q1
        if x < 0:
            x += N
    return x % N


P = None


def init():
    global P
    P = primorial(PLIM)


def check(e):
    N = 3 * (1 << e) + 1
    g = math.gcd(N, P % N)
    if g > 1:
        assert N % g == 0 and N > PLIM
        return (e, "FACTOR")
    if fermat(e) != 1:
        return (e, "FERMAT")
    return (e, "PRP")


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    n = N_TARGET

    # self-tests
    for e0 in (5, 6, 8, 12, 100, 1743, 2208, 3001):
        N0 = 3 * (1 << e0) + 1
        assert fermat(e0) == pow(BASE, N0 - 1, N0), e0
    init()
    assert check(2208)[1] == "PRP" and check(2816)[1] == "PRP" and check(3912)[1] == "PRP"   # known primes
    assert check(1743)[1] == "FACTOR" and check(2209)[1] != "PRP"

    phi = totients(n)
    exponents = set()
    nonint = 0
    for k in range(1, n):
        num = 4 * phi[k] + phi[n - k]                 # e = num / 8
        if num % 8 == 0:
            exponents.add(num // 8)
        else:
            nonint += 1
    exps = sorted(exponents)
    print("n =", n)
    print("k with non-integer exponent:", nonint, "; k with integer exponent:", n - 1 - nonint)
    print("distinct integer exponents:", len(exps), "min", exps[0], "max", exps[-1], flush=True)

    result = {}
    with Pool(nproc, initializer=init) as pool:
        for e, kind in pool.imap_unordered(check, exps, chunksize=4):
            result[e] = kind
    assert len(result) == len(exps)
    nfactor = sum(1 for v in result.values() if v == "FACTOR")
    nfermat = sum(1 for v in result.values() if v == "FERMAT")
    prp = sorted(e for e, v in result.items() if v == "PRP")
    print("composite by factor below 10^6:", nfactor, "; composite by Fermat base %d:" % BASE, nfermat,
          "; probable primes:", prp)
    if not prp:
        print("RESULT: n = %d has NO representation n = k + m with 3*2^(phi(k)/2+phi(m)/8)+1 prime"
              "  -> COUNTEREXAMPLE VERIFIED" % n)
        return 0
    print("RESULT: not verified; exponents passing the Fermat test:", prp)
    return 1


if __name__ == "__main__":
    sys.exit(main())
