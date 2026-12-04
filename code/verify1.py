#!/usr/bin/env python3
"""
Verification script #1 (gmpy2) for a counterexample to
Z.-W. Sun, "Conjectures on representations involving primes", Conjecture 3.27(ii), first assertion:
  "Any integer n > 25 can be written as k + m (k, m positive integers) with
   3 * 2^(phi(k)/2 + phi(m)/8) + 1 prime."

For the given n it proves: for EVERY k in 1..n-1, with m = n-k, the exponent
e = phi(k)/2 + phi(m)/8 is either not an integer (so 3*2^e+1 is not an integer, hence not prime),
or N_e = 3*2^e + 1 is composite.  Compositeness is certified rigorously either by
  (a) an explicit nontrivial divisor g = gcd(N_e, primorial(10^6)) with 1 < g < N_e, or
  (b) a failed Fermat test: 3^(N_e - 1) mod N_e != 1 (computed by e squarings with the
      special-form reduction 3*2^e == -1 mod N_e; self-tested against gmpy2.powmod).
If some N_e passes the Fermat test the script reports it (then n would NOT be a counterexample).

usage: python3 verify1.py [n] [nproc]     (default n = 62191); results are checkpointed in verify1_<n>.log
"""
import sys, os
from multiprocessing import Pool
import gmpy2
from gmpy2 import mpz

n = int(sys.argv[1]) if len(sys.argv) > 1 else 62191
nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 8
LOG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify1_%d.log" % n)

def totients(N):
    phi = list(range(N + 1))
    for i in range(2, N + 1):
        if phi[i] == i:            # i is prime
            for j in range(i, N + 1, i):
                phi[j] -= phi[j] // i
    return phi

P = None
def init():
    global P
    P = gmpy2.primorial(10**6)

def fermat3_special(e):
    """3^(N-1) mod N for N = 3*2^e+1, computed as (3^3)^(2^e) by e squarings.
    Reduction uses 3*2^e == -1 (mod N): x = q*2^e + r, q = 3q' + s  =>  x == r + s*2^e - q' (mod N)."""
    N = 3 * (mpz(1) << e) + 1
    mask = (mpz(1) << e) - 1
    x = mpz(27)
    for _ in range(e):
        x = x * x
        q = x >> e; r = x & mask
        qq, s = gmpy2.f_divmod(q, 3)
        x = r + (s << e) - qq
        if x < 0: x += N
    return x % N

def check(e):
    N = 3 * (mpz(1) << e) + 1
    g = gmpy2.gcd(N, P)
    if 1 < g < N:
        assert N % g == 0
        return (e, "FACTOR", int(g))
    r = fermat3_special(e)
    if r != 1:
        return (e, "FERMAT3", int(r % 10**12))   # last 12 digits of the residue 3^(N-1) mod N
    return (e, "PRP", 1)

if __name__ == "__main__":
    # self-test of the special-form exponentiation against GMP's generic powmod
    for e0 in (5, 6, 8, 12, 1743, 2208, 3912, 4999, 9001):
        N0 = 3 * (mpz(1) << e0) + 1
        assert fermat3_special(e0) == gmpy2.powmod(3, N0 - 1, N0), e0
    assert fermat3_special(3912) == 1 and fermat3_special(2208) == 1   # known Proth primes 3*2^e+1
    phi = totients(n)
    assert phi[1] == 1 and phi[2] == 1 and phi[10] == 4 and phi[62191 if n >= 62191 else 1] in (1, phi[62191 if n >= 62191 else 1])
    E = {}
    nonint = 0
    for k in range(1, n):
        m = n - k
        num = 4 * phi[k] + phi[m]          # e = num / 8
        if num % 8 == 0:
            E.setdefault(num // 8, k)       # remember one k giving this exponent
        else:
            nonint += 1
    exps = sorted(E)
    print("n =", n)
    print("k with non-integer exponent:", nonint, "; k with integer exponent:", n - 1 - nonint)
    print("distinct integer exponents:", len(exps), "min", exps[0], "max", exps[-1])
    done = {}
    if os.path.exists(LOG):
        for line in open(LOG):
            t = line.split()
            if len(t) == 3:
                done[int(t[0])] = (t[1], int(t[2]))
    todo = [e for e in exps if e not in done]
    print("already done:", len(done), "todo:", len(todo)); sys.stdout.flush()
    if todo:
        with Pool(nproc, initializer=init) as pool, open(LOG, "a") as f:
            for (e, kind, w) in pool.imap_unordered(check, todo, chunksize=4):
                f.write("%d %s %d\n" % (e, kind, w)); f.flush()
                done[e] = (kind, w)
    assert all(e in done for e in exps)
    nf = sum(1 for e in exps if done[e][0] == "FACTOR")
    nfe = sum(1 for e in exps if done[e][0] == "FERMAT3")
    prp = [e for e in exps if done[e][0] == "PRP"]
    print("composite by explicit factor:", nf, "; composite by Fermat base 3:", nfe, "; probable primes:", prp)
    if not prp:
        print("RESULT: n = %d has NO representation n = k + m with 3*2^(phi(k)/2+phi(m)/8)+1 prime  -> COUNTEREXAMPLE VERIFIED" % n)
    else:
        print("RESULT: not a counterexample; exponents", prp, "e.g. k =", [E[e] for e in prp])
