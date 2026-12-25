#!/usr/bin/env python3
"""Independent stdlib verifier for Erdős #420 census.
- Exact rational F_C(n) via Legendre exponents for n<=2000; dyadic minima
  compared with data/dyadic.csv.
- Exact recomputation (prime factors of the window only) of log F at the
  last-block argminima for C=1,2,3; h=floor((ln n)^C) checked with Decimal.ln.
- Negative controls.
"""
import csv, math
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path
ROOT = Path(__file__).resolve().parent
getcontext().prec = 50

def primes_upto(n):
    sieve = bytearray(b"\x01")*(n+1); sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n**0.5)+1):
        if sieve[i]: sieve[i*i::i] = b"\x00"*len(sieve[i*i::i])
    return [i for i in range(n+1) if sieve[i]]

def h_decimal(C, n):
    v = Decimal(n).ln()
    return int(v**C)  # floor for positive v

def e_fact(p, n):
    e = 0
    while n: n //= p; e += n
    return e

def F_exact(C, n, primes):
    h = h_decimal(C, n)
    F = Fraction(1)
    for p in primes:
        if p > n+h: break
        F *= Fraction(e_fact(p, n+h)+1, e_fact(p, n)+1)
    return F

def logF_window(C, n):
    """log F via distinct prime factors of window numbers (n, n+h]."""
    h = h_decimal(C, n)
    primes = primes_upto(int((n+h)**0.5)+1)
    facs = set()
    for t in range(n+1, n+h+1):
        x = t
        for p in primes:
            if p*p > x: break
            if x % p == 0:
                facs.add(p)
                while x % p == 0: x //= p
        if x > 1: facs.add(x)
    return sum(math.log(e_fact(p, n+h)+1) - math.log(e_fact(p, n)+1) for p in facs), h

def main():
    rows = list(csv.DictReader(open(ROOT/"data/dyadic.csv")))
    primes = primes_upto(3000)
    for C in (1, 2, 3):
        vals = {}
        for n in range(3, 2048):
            vals[n] = math.log(F_exact(C, n, primes))
        for r in rows:
            if int(r["C"]) != C: continue
            lo, hi = int(r["lo"]), int(r["hi_exclusive"])
            if hi > 2048: continue
            block = {n: v for n, v in vals.items() if lo <= n < hi}
            argmin = min(block, key=block.get)
            assert argmin == int(r["argmin"]), (C, lo, argmin, r)
            assert abs(block[argmin] - float(r["min_logF"])) < 1e-12, (C, lo)
    print("exact rational dyadic minima agreement, C=1,2,3, blocks up to 2048: OK")
    # n=3 boundary: F=2 exactly for every C (h=1, tau(4!)/tau(3!)=8/4),
    # so it must not be counted in F<2 (correction 2026-12-25).
    for C in (1, 2, 3):
        assert F_exact(C, 3, primes) == 2, C
    print("exact F_C(3)=2 for C=1,2,3 (not counted in F<2): OK")
    last = {}
    for r in rows:
        last[int(r["C"])] = r
    for C in (1, 2, 3):
        r = last[C]; n = int(r["argmin"])
        logF, h = logF_window(C, n)
        assert abs(logF - float(r["min_logF"])) < 1e-9, (C, n, logF, r["min_logF"])
        print(f"C={C} last-block argmin n={n} h={h} logF={logF:.12f} exact-window recomputation: OK")
    # negative controls
    logF, h = logF_window(2, int(last[2]["argmin"]))
    try:
        assert abs(logF - (float(last[2]["min_logF"]) + 0.01)) < 1e-9
        raise SystemExit("negative control FAILED")
    except AssertionError:
        print("negative control (mutated min_logF): detected OK")
    print("ALL CHECKS PASSED")

if __name__ == "__main__":
    main()
