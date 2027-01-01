# Numerical certificates for fixed plans and repeated buyers

## Independent check of Appendices A.3, A.4 and A.10

Run from the repository root on a Linux CPU with Bash, GNU coreutils and
CPython 3.11 or 3.13. This check uses only the Python standard library.
It constructs every finite witness from the formulas and integer matrices
in the proofs. It requires no trial records or service access.

```bash
export OUT=/absolute/path/to/a/new/directory/outside/the/package
bash certificates/check.sh
(cd "$OUT" && sha256sum -c SHA256SUMS)
```

The command writes all 50 comparison matrices to `channels.csv`, checks the
canonical byte sequence and validates the inequalities with rational
arithmetic. It also checks both matrices printed in A.10 and the finite
bounds in A.3 and A.4. The output directory must start empty. To check the
mathematical inequalities on a different proposed file without requiring
the same construction, run the following command without `--check-bytes`.

```bash
python3 -B -S certificates/verify.py "$OUT/channels.csv"
```

## Reproduce all checks

This longer run adds the fixed-pair calculations of Proposition A.11
(Appendix A.9) and the sensitivity analysis of midpoint calibration in D.6.
Use another empty output directory. The midpoint comparison imports
`paircalc.py` from the sibling directory `nonjoin-endpoints/`.

```bash
export WORK=/absolute/path/outside/the/package
mkdir -p "$WORK"
python3.11 -m venv "$WORK/cert-env"
export PYTHON="$WORK/cert-env/bin/python"
"$PYTHON" -m pip install -r certificates/requirements.txt
export OUT="$WORK/certificates"
bash certificates/run.sh
(cd "$OUT" && sha256sum -c SHA256SUMS)
```

## Cap errors and finite call budgets

For A.3, `finite.py` bounds the change in the exact interval cap when
`exp(0.5)` is rounded up to `1648721271/1000000000`. For a fixed peak `v`,
the derivative of the hit probability with respect to the log ratio is
the negative covariance of the hit indicator and the distance to `v`.
Their ranges give the bound `k/4`. Taking a maximum over peaks preserves
this bound. The script brackets the exponential with a Taylor sum and
geometric remainder, then uses `log(1+x) <= x` to check the error at
widths 1, 64 and 2,048. The final ceiling on a grid with spacing `2^-52`
adds at most one grid step. This argument assumes exact cap evaluation at
the rounded ratio. It does not bound errors in floating-point sweeps or
convolutions. The separate 24-bit score grid in A.3 applies to WN.

For the fixed-pair proposition in A.4, `finite.py` evaluates all four
specified values of `M`. Alternating Taylor sums of degrees 28 and 29
enclose the exponential decays. Binomial recurrences round outward in
units of `10^-22`. For the power ceiling, the code finds a nonnegative
dual multiplier by binary search on a grid of step `10^-8`. The upper
bound uses the upper mark mass multiplied by the positive part of the
upper alternative mass minus the multiplier times the lower reference
mass. Any multiplier gives a valid bound. For the achievable power, the
test allocates level 0.05 to the upper tail of each conditional reference
binomial separately, using an upper envelope and rounding the tie
probability down. It averages the resulting lower bounds on power with
lower bounds on the alternative retention masses. This check does not
assume a common retention rate under all private services.

## One fixed pair

`envelope.py` evaluates the randomized binomial Neyman–Pearson bound with
interval arithmetic. The model has independent releases from one fixed
neighboring pair. The true pure privacy parameter is 1. Tests of 0.5 use
level 0.05. The number of correct endpoint guesses in the extremal
randomized-response experiment has success probability
`exp(t) / (1 + exp(t))` at parameter `t`. The script brackets the first
budget attaining 80% power. At six calls it integrates power over the tested
parameter to bound the capped mean and expected positive shortfall. It also
evaluates the inversion grid 0.02, 0.04, ..., 1.10. The upper envelope need
not be attainable for a particular channel.

`calibrate.py` compares four midpoint rules for integer Laplace releases
whose centers differ by `d` and whose scale is `d / t`. It evaluates
`d = 1` for unit changes, `d = 1000` for the clipped sum in pence and
`d = 165` for the smaller odd price gap. An exact midpoint tie uses a fair
coin. Suppressing outputs below 16 preserves the classification for centers
16 and 17. Other censoring thresholds can change the classification law.

* **BayE** splits calls evenly. For each pair of error counts, the code
  integrates two independent Jeffreys posteriors using the Laplace ROC
  boundary. It checks the rejection table with a second quadrature order.
  The posterior endpoint has no general frequentist coverage guarantee.
* **BayE-adjusted** retains each BayE rejection with a common probability
  for the tested level, distance and sample size. Given total errors, the
  split is hypergeometric. This yields a Bernstein polynomial for size as
  a function of the common error probability. The code restricts the
  polynomial to the null interval from the smallest permitted error rate
  through one half and rounds its coefficients upward using integers.
  It uses the largest coefficient as an upper bound. The adjustment
  applies to this decision table and the symmetric midpoint error model.
  It does not certify arbitrary private services. The common retention
  probability can make the first grid tests conservative and strongly
  limit the endpoint after prefix inversion.
* **Hidden-pair** chooses an independent fair endpoint at each call and
  tests the number of correct guesses using the pure-DP upper limit on
  guessing accuracy. The midpoint guess is fixed in advance.
* **Pair** calibrates the same statistic to the specified integer Laplace
  law. Both count-based rules allow odd budgets in this sensitivity
  check. BayE uses even totals. Compare these budget grids separately
  from a balanced, even-only service experiment.

All four rules use a shared uniform tie draw across the grid. The code
integrates it out with prefix minima. It reports probabilities as fractions,
including the control rejection at 0.5 and coverage at 1. Each budget is
fixed before testing. The budget sweep compares independent design choices
and does not provide an optional stopping rule.

## Three buyers with two purchases each

`jloss.py` constructs comparison channels for the pooled purchase count
`J`. For a mask with `a` buyers having one selected purchase and `b`
having two, the purchase count is `a + 2b` and the buyer count `U` is
`a + b`. Rows are ordered by increasing `b`, then increasing `a`.
After subtracting the public offset, columns represent reports at most
zero, exactly one, exactly two and at least three. The two exterior bins
can be expanded using the same conditional geometric tails for each
channel. A comparison of the full reports then has the same divergence
as the comparison of these four bins.

For `J` the alternative uses unit-scale integer Laplace noise. At
`h = 0.02, 0.04, ..., 1.00`, `jloss.py` fits a separate channel. It
eliminates the fourth entry of each row by normalization and maximizes
the pooled log likelihood with log barriers on the 96 directed
inequalities, using ratio `exp(h) - 10^-5`. The construction starts
from uniform rows. Newton steps use 42-digit decimal arithmetic and
round-to-nearest-even. Barrier weights run from `10^-2` to `10^-11`.
The first three entries of each row are rounded to integer numerators
over `10^9`. The fourth closes the row sum. This yields a deterministic
set of witnesses. No historical solver output is needed.

The canonical file has no header. Each line contains the integer `100h`
followed by the 40 numerators in row-major order, separated by commas
with a final LF. The SHA-256 digest is
`4b25bc072aaab5e81b1e0da469bb7b733f08fbff9c2fec280c2eedb0a19e6b04`.

The proof depends solely on feasibility and the final inequalities.
`verify.py` checks positive entries, row sums and all 24 directed
transitions in each of four bins at all 50 levels. The verifier uses
rational series bounds for logarithms and exponentials. For each level
it computes an upper bound on the pooled KL divergence and verifies
the resulting power ceiling in units of `10^-4` for eight groups and
six calls. The continuous bound integrates an upper step function.
The checks fail if any privacy inequality fails or if either capped
mean exceeds the bound stated in A.10. The verifier also checks the
separate six-call power and 80% budget inequalities using the printed
comparison matrix with denominator 4,000.

The second proof matrix concerns a distinct alternative with
`exp(theta) = 5/3`. For `U`, the verifier checks equality of the
conditional report laws using exact mask multiplicities. This statement
does not apply to the unit-scale alternative or to a score that observes
the complete buyer configuration.

## Output files

| File | Contents |
|---|---|
| `envelope.log` | Outward interval bounds for power, capped means and shortfall |
| `power.csv` | Fixed-budget model power and control rejection through each first crossing |
| `calibration.csv` | Rational size upper bounds and retention factors for each adjusted test |
| `sensitivity.csv`, `sensitivity.log` | Six-call statistics and the first model crossing, in column order |
| `channels.csv` | One row per tested level, containing the level in hundredths and 40 integer numerators with denominator one billion |
| `finite.log` | Ratio and rounding bounds in A.3, dual multipliers and conditional binomial bounds in A.4 |
| `verification.log` | Rational checks, divergence bounds and their power and shortfall consequences |
| `SHA256SUMS` | Checksums for the files generated by this run |
