# Retail distinct counts with up to 128 purchases

This driver reproduces row 2 of Figure 2(a,c), the scoring comparison in Section 6.5 and Table 43 in Appendix D.5. It checks the example in Figure 2(b) and Figure 5. Section 4.1 explains the role of buyer multiplicity. The all-distinct layout illustrates the one-class case of Proposition 4.3 in Section 4.2. See Sections 3.3–3.4, 5.1 and 6.5. The [smaller Retail study](../free-choice/README.md) covers the COUNT row and separate Appendix D.5 checks.

## Running the experiment

Start in the repository root on a Linux CPU server with Bash, GNU coreutils, Python 3.11 and a C++17 compiler with OpenMP. Save the original [UCI Online Retail archive](https://archive.ics.uci.edu/dataset/352/online+retail) as `352.zip`. The catalogue builder checks its SHA-256 digest. Point OUT at a new or empty directory on the server. JOBS controls the number of worker processes.

```bash
sha256sum --quiet -c SHA256SUMS
python3.11 -m venv /absolute/path/to/venv
source /absolute/path/to/venv/bin/activate
python -m pip install -r sql-study/planning/requirements.txt pandas==2.3.3
export RETAIL_ZIP=/absolute/path/to/352.zip
export OUT=/absolute/path/to/empty/experiment-directory
export JOBS=4
bash distinct-128/run.sh
(cd "$OUT" && sha256sum --quiet -c outputs.sha)
```

Keep the sibling directories in place. The script builds the scoring kernels in OUT, uses the input builder and integer Laplace measurement in the nonjoin directories, and checks the first Nested interval with the Figure 5 driver. The planning seeds are fixed. OpenDP draws fresh noise for the independent evaluation, so held-out rates vary across runs.

## Input and search

1. Each call reports one distinct count per product for eight Retail products. Keep ten purchases by ten different buyers fixed within each product. Exclude those buyers from the pool and retain up to the first two eligible purchases per other buyer. In panel (a), the two factors give the number of candidate buyers and the number of purchases per buyer.
2. Let `k` be the number of candidate purchases per product and `p` the number of buyer pairs. There are `k − 2p` single purchases and `k − p` candidate buyers. Use the same layout across products. Take pairs first and then singles from other buyers in deterministic order. Exclude all unselected rows. Draw an independent fair bit for each candidate purchase.
3. In the primary comparison both methods must use exactly 128 purchases per product. Search the 65 layouts from zero through 64 pairs. In the separate variable-width comparison enumerate all 4,224 layouts with one through 128 purchases. The search does not vary the product set or ordering, allow more than two purchases per candidate buyer, or combine different layouts across products.
4. Each method applies its own score to the same simulated reports per layout. The common external search is an adaptation for Adaptive. It preserves the sequential prediction rule. For PrivGauge use Nested throughout this experiment, averaging over possible distinct counts at each total number of included rows. The separate six-row study can use Weighted Nested for repeated buyers.
5. Use 3,072 simulated audits per layout with claim 0.5, level 0.05 and unit noise scale. Reserve the smallest budget whose simultaneous one-sided KL lower limit reaches 80%. Adjust over both scores, all layouts in that menu and 16 budgets. Break ties by width, then by the layout key. In the wider menu, reuse the fixed-width pilots and recompute the limits with the larger correction. For smaller widths, stop after the largest budget already feasible for the two methods. A larger budget cannot improve the choice.
6. Freeze the selections before evaluation. For each selected or reference layout, evaluate 32,768 fresh audits per arm. DuckDB computes grouped distinct counts on the submitted purchases and verifies them against the mask calculation. OpenDP adds integer Laplace noise of scale one for the alternative and two for the private control. Evaluate each budget separately with an integrated tie probability. The first observed crossing never changes a reservation.

## Reading the files in OUT

- `pool.log` and `pool.json` describe the eight product pools. `fig4.txt` checks the first interval for the illustrative report in Figure 2(b). The grid displays one possible call. It is independent of the trials used to measure power.
- `pilot.tsv` lists the two estimates per budget in alternating order. In `locked.json`, read the two records of `choices.fixed` or `choices.upto` in PrivGauge, Adaptive order. The fields `k`, `p` and `B` give width, pairs and reserved calls. `targets` includes preset layouts. The program checks both the source and plan manifests before completing evaluation.
- `check.log` verifies scoring kernels and recomputes the selections using a separate KL check. `reference.log` compares the two-call pilot for 128 different buyers with the general scorer. `onecall.txt` gives a power ceiling against the legal scale-two comparator for the eight-product noise model. This ceiling concerns a single call.
- `summary.txt` reports six-call power (P6) and false-positive rate (F6) as percentages. The B80 triple gives the first observed crossing and its simultaneous lower and upper limits. The sentinel 17 means the curve did not cross through 16 calls. In `summary.json`, rates are fractions and the keys are `k-p-score`, with 0 for Nested and 1 for Adaptive.
- For row 2 in Figure 2(c), read the preset from `128-64-0` in `summary.json`. For each method read `k` and `p` from `choices.fixed` in `locked.json`. Match the method to its own input in `summary.txt` using `k` purchases and `k − p` buyers. Only the last block of Table 43 uses `choices.upto`.
- For the scoring comparison in Section 6.5 and Table 43, hold the 128 distinct buyers fixed. Compare `power[5]` for Nested (`128-0-0`) and Adaptive (`128-0-1`) on identical reports. Adaptive's independently selected plan in row 2 can differ from this common input. The selection and scoring gains have different reference points and cannot be added.
- The rate bands use simultaneous KL limits across evaluated layouts, scores, arms and budgets. The approximate 95% intervals for five contrasts use a Bonferroni correction. Comparisons on the same layout pair trials. Comparisons across layouts use independent samples. Compute differences before rounding.
- `repeats.json` records 12 additional simulated pilots with 65 layouts through six calls and the original 16-budget correction. These runs measure selection stability and never replace the main evaluation.

