#!/usr/bin/env python3
"""
Verification script #2 (independent of verify1.py: different totient algorithm, different
small-factor method, different big-integer library (FLINT via python-flint), different test/base).

Claim checked for the given n (default 62191):
  there is NO k in {1,...,n-1} such that e = phi(k)/2 + phi(n-k)/8 is an integer and
  3*2^e + 1 is prime.
(Counterexample to Conjecture 3.27(ii), first assertion, of Z.-W. Sun,
 "Conjectures on representations involving primes", arXiv:1211.1588.)

Certificates of compositeness of N = 3*2^e + 1:
  (a) an explicit prime p < 10^6 with 3*2^e + 1 == 0 (mod p), found by walking the residues of
      3*2^e mod p (numpy), then re-checked with Python's pow; N > p is checked too;
  (b) Euler-type test with base a = 15 (log tag EULER15; entries tagged EULER5 come from an earlier
      run of the same test with base 5 and generic FLINT powmod): x = a^((N-1)/2) mod N; if x is
      neither 1 nor N-1 then N is composite (for a prime N coprime to a, a^((N-1)/2) = +-1 mod N;
      every N reaching this test has no prime factor < 10^6, so gcd(a, N) = 1).
usage: python3 verify2.py [n] [nproc]
"""
import sys, os
from fractions import Fraction
from multiprocessing import Pool
import numpy as np

n = int(sys.argv[1]) if len(sys.argv) > 1 else 62191
nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 8
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify2_%d.log" % n)
PLIM = 10**6

def phi_table(N):
    # smallest-prime-factor sieve, then phi by the multiplicative formula
    spf = list(range(N + 1))
    i = 2
    while i * i <= N:
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    phi = [0, 1] + [0] * (N - 1)
    for x in range(2, N + 1):
        p = spf[x]; y = x // p
        phi[x] = phi[y] * p if y % p == 0 else phi[y] * (p - 1)
    return phi

def euler15(e):
    """w = 15^((N-1)/2) mod N for N = 3*2^e+1, via FLINT integers.
    (N-1)/2 = 3*2^(e-1).  With fold(z) = 3*(z mod 2^e) - floor(z / 2^e) == 3z (mod N) (because
    3*2^e == -1 mod N), iterate u <- fold(fold(u^2)) == 9u^2, so v = 9u satisfies v <- v^2.
    Start u = 375 (v = 3375 = 15^3); after e-1 steps v = 15^(3*2^(e-1))."""
    from flint import fmpz
    N = fmpz(3) * fmpz(2) ** e + 1
    mask = fmpz(2) ** e - 1
    u = fmpz(375)
    for _ in range(e - 1):
        z = u * u
        y = 3 * (z & mask) - (z >> e)
        u = 3 * (y & mask) - (y >> e)
    w = (9 * u) % N
    return w, N

def euler5(e):
    w, N = euler15(e)
    if w == 1 or w == N - 1:
        return (e, "PASS", 0)
    return (e, "EULER15", int(w) % 10**12)

if __name__ == "__main__":
    # self-test of the special-form exponentiation against FLINT's generic modular power
    from flint import fmpz
    for e0 in (5, 6, 8, 12, 1743, 2208, 3912, 5000, 9001):
        w0, N0 = euler15(e0)
        assert w0 == pow(fmpz(15), (N0 - 1) // 2, N0), e0
    for e0 in (2208, 3912):                    # known Proth primes 3*2^e+1 must give +-1
        w0, N0 = euler15(e0); assert w0 == 1 or w0 == N0 - 1
    phi = phi_table(n)
    # spot-check the totient table against sympy
    from sympy import totient, isprime
    import random
    random.seed(1)
    for x in [1, 2, 3, 4, 6, 12, n - 1, n] + [random.randrange(1, n + 1) for _ in range(300)]:
        assert phi[x] == int(totient(x)), x
    exps = {}
    for k in range(1, n):
        e = Fraction(phi[k], 2) + Fraction(phi[n - k], 8)
        if e.denominator == 1:
            exps.setdefault(int(e), []).append(k)
    E = sorted(exps)
    print("n =", n, "; k with integer exponent:", sum(len(v) for v in exps.values()),
          "; distinct exponents:", len(E), "min", E[0], "max", E[-1])
    emax = E[-1]
    # (a) small prime divisors: walk r_e = 3*2^e mod p for all primes 5 <= p < PLIM simultaneously
    sieve = np.ones(PLIM, dtype=bool); sieve[:2] = False
    for i in range(2, int(PLIM ** 0.5) + 1):
        if sieve[i]: sieve[i * i::i] = False
    primes = np.nonzero(sieve)[0].astype(np.int64)
    primes = primes[primes >= 5]
    inE = np.zeros(emax + 1, dtype=bool); inE[E] = True
    r = np.full(primes.shape, 3, dtype=np.int64)      # 3*2^0
    target = primes - 1
    witness = {}
    for e in range(1, emax + 1):
        r <<= 1
        r -= primes * (r >= primes)
        if inE[e]:
            hit = np.nonzero(r == target)[0]
            if hit.size:
                witness[e] = int(primes[hit[0]])
    for e, p in witness.items():                        # independent re-check of each witness
        assert isprime(p) and (3 * pow(2, e, p) + 1) % p == 0 and 3 * 2 ** 20 + 1 > p and e >= 20
    rest = [e for e in E if e not in witness]
    print("composite by explicit prime factor < 10^6:", len(witness), "; remaining for Euler test:", len(rest))
    sys.stdout.flush()
    done = {}
    if os.path.exists(LOG):
        for line in open(LOG):
            t = line.split()
            if len(t) == 3: done[int(t[0])] = (t[1], int(t[2]))
    todo = [e for e in rest if e not in done]
    print("already done:", len(done), "todo:", len(todo)); sys.stdout.flush()
    if todo:
        with Pool(nproc) as pool, open(LOG, "a") as f:
            for (e, kind, w) in pool.imap_unordered(euler5, todo, chunksize=2):
                f.write("%d %s %d\n" % (e, kind, w)); f.flush()
                done[e] = (kind, w)
    passed = [e for e in rest if done[e][0] not in ("EULER5", "EULER15")]
    print("composite by Euler test (base 5 or 15):", len(rest) - len(passed), "; exponents passing (possible primes):", passed)
    if not passed:
        print("RESULT: n = %d has NO representation n = k + m with 3*2^(phi(k)/2+phi(m)/8)+1 prime  -> COUNTEREXAMPLE VERIFIED" % n)
    else:
        print("RESULT: not verified as counterexample; possible prime exponents", passed, [exps[e][:3] for e in passed])
