# Finite-budget check for Proposition 5.5 and Appendix A.7

Run the following command from this directory with Python 3.8 or newer.

```sh
python3 -B verify.py
```

The script uses the standard library, takes no arguments, and prints the checks
to standard output. It requires no data, random seed, solver, or network access.
A failed inequality raises an exception. The certificate gives a deterministic power bound for an idealized score.
The [planning study](../planning/README.md) evaluates finite-budget decisions separately.

## Scope

The design uses two independent fair candidate bits per cell, count
`J = 0, 1, 2`, centers `(2 + J)^2`, and independent integer Laplace noise
of scale 7. The true loss is 1. The test of 0.98 has level 0.05.
A cell is one group in one call, so the certificate uses `B * G` cells.
It addresses a single tested parameter. It does not certify the entire
inverted confidence grid or the rounded production scorer.

## Verification

1. Enlarge the rectangle containing all alternative posterior ratios and
   shrink the feasible rectangle under the claim. Evaluate each of the six
   proper nonempty count subsets at the corners. The script checks strict
   slack even with these conservative rectangles.
2. For a report of at least 16, the fractional split is `(q, 0, 1)` with
   `q = exp(0.98) / (2 + exp(0.98))`. The script checks feasibility of
   moving enough mass from count two to count one to saturate the violated
   edge. This transfer upper-bounds the gain of any split by exactly the
   advantage achieved by the fractional split.
3. Use the first 90,000 high reports in a fixed ordering of 360,000 cells.
   Require at least 51,655 hits and never reject on a shortage. Hoeffding's
   inequality bounds the shortage probability. Conditional on the reports,
   compare the reference and alternative binomial tails. The likelihood
   ratio test of the complete exact WN layers is at least as powerful as
   this feasible conditional test. These constants establish a sufficient budget. The minimum remains open.

The exponential bounds use rational Taylor sums with a geometric remainder.
Binomial tails use conservative finite-decimal hit rates and a positive
downward recurrence with 48-digit directed rounding. No floating-point
normal approximation enters the certificate.
