# Adversarial review — Erdős #420

- Definition: natural log (as in the source), floor, n>=3 so h>=1.
- Segmented factorisation edge cases: prime t (logR=log 2), prime powers,
  t=p*q with q<p (large prime factor handled by the remainder branch with
  e=(t-1)/p). Validated against exact rational F (Legendre) for all
  n<2048, C=1,2,3, and against the previously published scan extrema.
- h=floor((ln n)^C) in double: checked with Decimal.ln at argminima.
- Negative control: mutated min_logF is detected by verify.py.
- Floating-point caveat as in README; exact argmin recomputation included.

Clean-copy test: the package was copied to a fresh directory, hashes checked
against SHA256SUMS, and verify.py rerun there (see batch record).
