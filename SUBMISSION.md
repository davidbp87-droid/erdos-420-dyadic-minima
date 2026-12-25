# Submission — Erdős #420 — dyadic minima of tau((n+floor((ln n)^C))!)/tau(n!) for C=1,2,3, n<=5*10^7

Repository: https://github.com/davidbp87-droid/erdos-420-dyadic-minima

## Problem and status
If tau counts divisors and F(f,n)=tau((n+floor(f(n)))!)/tau(n!), is
lim F((ln n)^C,n)=infinity for large C? (The two density questions for
f<=ln n have an accepted Lean partial claim, Dec 2026; the divergence
question remains open. A Nov 2026 note claims density-one divergence for
C>2, which does not settle the limit.)

## Result
Exact census (floating-point logF, see caveats) for every n=3..50,000,000
and C=1,2,3. Last dyadic block [33,554,432, 50,000,001):
- C=1: min logF=0.001717861742 (F=1.001719) at n=44,444,359, h=17.
- C=2: min logF=11.018625487108 (F=60,999.777) at n=40,293,606, h=306.
  Previous block [16,777,216,33,554,432): min F=94,370.376 at n=18,687,588.
  Dyadic minima of logF for C=2 plateau around 10-11.5 from n~10^5 to 5*10^7.
- C=3: min logF=361.457812413573 at n=35,806,560, h=5,262.
Count of n<=5*10^7 with F<2: C=1: 9,468,787; C=2 and C=3: 0.
(Corrected 2026-12-25: at n=3, F=2 exactly for every C, since h=1 and
tau(4!)/tau(3!)=8/4; floating-point logF fell just below log 2 and
was wrongly counted. The comparison now uses a 1e-9 tolerance, the
full census was rerun, and verify.py checks F_C(3)=2 exactly.)
This extends the previously located scan (F(ln n) to 2*10^6, F((ln n)^2) to
2*10^5; its extrema 1.012830934822 at n=1,845,847 and 31,248.165994 at
n=180,812 are reproduced exactly by this code).

## Method and verification
logR[t]=log(tau(t!)/tau((t-1)!)) = sum_{p|t} log((e_p(t-1)+v_p(t)+1)/(e_p(t-1)+1))
by segmented factorisation; Kahan prefix sums in a circular buffer;
logF = prefix[n+h]-prefix[n]. Natural logarithm, h=floor((ln n)^C).
Independent verification: verify.py (Python standard library only) —
see ADVERSARIAL.md for the checks and negative controls. Reproduction:
```
gcc -O2 -std=c11 -o main main.c -lm && nice -n 10 ./main 50000000 data/dyadic.csv && python3 verify.py
```

## Caveats
logF values are double-precision with Kahan summation; the argminima of the
last block were recomputed exactly (rational window product) by verify.py
and agree to <1e-9. A dyadic minimum could in principle be misidentified
only if two values in a block differed by <~1e-7; no such near-tie is
claimed to be excluded beyond the exact argmin recomputation. No OEIS
sequence for this quantity was identified in a bounded search.

## Authorship and disclosures

- Author: David Balsa <davidbp87@gmail.com>
- Consent to publish: yes.
- AI disclosure: this work was produced with Muse (Meta) Spark 1.3.
  David Balsa authorised the work but did not personally check the mathematics.
- Peer review: none. This is a partial finite result; it does not solve the
  problem and is not claimed to be prize-eligible.
