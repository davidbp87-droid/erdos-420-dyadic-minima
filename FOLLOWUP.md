# Follow-up — Erdős Problem #420 (correction, 2026-12-25)

Thank you for the review. Corrected as indicated: at n=3, F=2
exactly for C=1,2,3 (h=1, tau(4!)/tau(3!)=8/4), but floating-point
logF fell just below log 2, so the F<2 counts were off by one. The
comparison in `main.c` now uses a 1e-9 tolerance, `verify.py` checks
F_C(3)=2 exactly, and the full census to 5*10^7 was rerun: counts
are now C=1: 9,468,787; C=2 and C=3: 0. Dyadic minima are unchanged.

Repository: https://github.com/davidbp87-droid/erdos-420-dyadic-minima

Publish consent: yes.

AI disclosure: produced by Muse (Meta) Spark 1.3 at David Balsa's
direction; he authorised the work and its publication but has not
personally checked the mathematics. Not human peer reviewed.

Signed: David Balsa <davidbp87@gmail.com>
