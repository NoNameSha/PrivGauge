# Retail input selection and scoring

This driver supplies the COUNT row of Figure 2(a,c) and the separate Appendix D.5 checks for COUNT DISTINCT with up to six candidates and HAVING at 15. Each report covers eight public groups. The driver also checks the first Nested interval in Figure 5. For rows 2 and 3 of Figure 2, follow the [128-purchase study](../distinct-128/README.md) and the [threshold study at 14](../sql-study/README.md#grouped-counts-and-suppression).

## Running the comparison

Use a full checkout of this repository. The driver imports the catalogue builder, SQL study and release implementation from sibling directories. Use a Linux CPU host with Python 3.11, GNU coreutils, Bash, g++ with C++17 and OpenMP, and the original [Online Retail archive](https://archive.ics.uci.edu/dataset/352/online+retail) saved as `352.zip`. The hourly loader checks the archive digest. This study only needs the Retail archive. Start in the root of the extracted package.

```bash
sha256sum --quiet -c SHA256SUMS
python3.11 -m venv /absolute/path/to/venv
source /absolute/path/to/venv/bin/activate
python -m pip install -r sql-study/planning/requirements.txt pandas==2.3.3
export RETAIL_ZIP=/absolute/path/to/352.zip
export OUT=/absolute/path/to/empty/experiment-directory
export JOBS=2
bash free-choice/run.sh
(cd "$OUT" && sha256sum --quiet -c outputs.sha)
```

The driver refuses to reuse a nonempty output directory. Each worker uses two OpenMP threads. Set JOBS to the number of simultaneous workers that fit your CPU allocation. The driver builds scoring kernels and input tables inside OUT. OpenDP draws fresh noise for each evaluation, so Monte Carlo estimates vary. Keep the original seed prefix in exp.py to reproduce the prespecified pilot draws.

## Protocol

1. Rebuild eight hourly pools and eight product pools. COUNT and HAVING use 16 purchases per hour. Vary one through six rows independently, fixing the rest. Rows are interchangeable for these queries. For HAVING, suppress counts below 15 **after** adding noise. For COUNT DISTINCT, keep ten buyers per product fixed and combine the paired and new purchase lists. Each product then offers 12 purchases by nine other buyers. Unselected purchases are excluded.
2. Enumerate all nonempty subsets of up to six eligible purchases per product. Keep one representative for each feasible vector of buyer multiplicities, using a common profile across groups. The canonical order places pairs first and breaks ties by buyer and row identifier. This is a search over 15 distinct-count profiles, six unfiltered widths and six filtered widths. It does not optimize disclosure order, group membership or different profiles in different groups. DuckDB checks every mask of each representative.
3. Give both methods the same external search procedure and pilot data. PrivGauge uses Nested on interchangeable rows and Weighted Nested when buyers repeat. Adaptive uses its own score on every profile. The search wrapper is part of the benchmark adaptation. It evaluates the full menu without early screening. Each plan uses 3,072 pilot trials with integer Laplace scale one, claim 0.5 and test level 0.05. Freeze the smallest budget whose simultaneous one-sided KL lower limit reaches 80% across both methods, the query's menu and 16 integer budgets. Break ties by candidate count, then by the deterministic profile key. The fixed-width distinct6 search is a separate check.
4. Execute 32,768 fresh audits per evaluated input and arm using DuckDB and the OpenDP integer Laplace measurement. Use scale one for the alternative and two for the control. Methods sharing an input see the same reports. Each prefix is a separate fixed-budget evaluation. Integrate over randomized cutoff ties. The observed first crossing never changes the reservation.
5. Repeat planning with 12 new seeds as a sensitivity check. These runs use simulated pilot reports only. The evaluations remain those of the original frozen plans. The review step recomputes all choices and checks that holdouts follow the freeze.

## Reading the outputs

- `menu.json`, `meta.json` and `frozen.json` give the row sets, subset counts, versions and selections. Each key has the form query_width_pairs. Read each selection as budget, total candidates, width, key, simulated power and lower confidence limit.
- `summary.txt` reports six-call power (P6) and control rejection (F6) in percent. For row 1 of Figure 2(c), use `P6` on the `count_1_0 PG` line for the preset and both `P6` values in the `primary count` block for the independently selected inputs. The preset for the separate small distinct-count study uses the pooled Nested score for `distinct_6_3`. The pooled score uses only the total number of included purchases. Read the PrivGauge and Adaptive columns from each query’s primary block. The detailed input lines label the same methods PG and AD and the total-only score `pooled`. `results.json` records rates as fractions. Use `having_6_0` and the primary HAVING block only for the separate threshold-15 comparison in Appendix D.5.
- To isolate input selection compare the fixed and selected Nested arms. To isolate scoring compare methods on identical reports, including the additional common six-row count check. For different selected widths, use independent-sample standard errors. The eight contrasts use Bonferroni-adjusted approximate 95% t intervals. Round differences only after subtraction. The B80 triple gives the first observed crossing and its simultaneous two-sided KL limits. The sentinel 17 indicates a crossing beyond the 16-call horizon.
- `stability.txt` and `sensitivity.json` describe the additional pilots. `fig4.txt` gives the first split, its posterior probability and DP cap for the 128-candidate example in Figures 2(b) and 5. This analytic check runs independently of the smaller Retail trials.
- See the [threshold study](../sql-study/README.md) for Retail HAVING at 14 and Tables 6 and 41–42, and the [fixed-report replay](../shortfall/README.md#repeated-buyers) for repeated buyers in Appendix D.2. These studies use separate trials.
