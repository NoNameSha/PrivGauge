# Fixed neighboring inputs for Retail aggregates

Appendix D.4, Table 40 extends the fixed-pair comparisons in Table 37. This study **requires three external source checkouts**. The code in this directory contains the experiment and its adapters. It includes no third-party implementation, data or saved run.

## Environment

Use Bash, g++ with C++17 and OpenMP, CPython 3.11 with SQLite, and an x86-64 Linux CPU server. From the repository root, prepare [the public catalogues](../nonjoin-catalogues/README.md) once and keep `CATALOGUES` set. The two inputs are `retail_ids.json` and `retail_sum.json`. Use a separate Python environment for these tools because this experiment uses OpenDP 0.14.2.

Set `WORK` to a writable directory outside the repository. If the tools are already present at the revisions below, reuse their parent directory as `TOOLS` and skip the clones.

```bash
export WORK=/absolute/path/to/experiment
export TOOLS="$WORK/tools"
mkdir -p "$TOOLS"
git clone https://github.com/cmla-psu/statdp.git "$TOOLS/statdp"
git -C "$TOOLS/statdp" checkout --detach d1f1e8fafa1fe15342dc9502654ec241585b9919
git clone https://github.com/eth-sri/dp-sniper.git "$TOOLS/dp-sniper"
git -C "$TOOLS/dp-sniper" checkout --detach ee087b2584ca97d1064154db5dd2bda0bb5a8ceb
git clone --filter=blob:none --no-checkout https://github.com/google/differential-privacy.git "$TOOLS/gdp"
git -C "$TOOLS/gdp" sparse-checkout set python/dp_auditorium
git -C "$TOOLS/gdp" checkout --detach 3bb0254727c3dae8ef73c539492bc075b1c3d8af

python3.11 -m venv "$WORK/pair-env"
export PY="$WORK/pair-env/bin/python"
"$PY" -m pip install --index-url https://download.pytorch.org/whl/cpu torch==2.15.0
"$PY" -m pip install -r nonjoin-pair-tools/requirements.txt
```

The launcher uses the source trees above directly. It compiles the bundled Nested scorer in `OUT`. The study runs on CPUs with a single numerical thread per worker.

## Execution

```bash
export CATALOGUES=/absolute/path/to/public/catalogues
SMOKE=1 JOBS=2 OUT="$WORK/pair-smoke" bash nonjoin-pair-tools/run.sh
JOBS=8 OUT="$WORK/pair-study" bash nonjoin-pair-tools/run.sh
(cd "$WORK/pair-study" && sha256sum -c SHA256SUMS)
```

Each run requires an empty output directory. Set `JOBS` from 1 to 8. The smoke test checks eight trials per arm and one timed run per method. Use only the full run for inference. The masks and auxiliary draws have fixed seeds. OpenDP generates fresh noise, so measured rates and first crossings vary across runs.

## Design

The SQLite fixture returns eight groups per call. The neighbors differ by one purchase in the first group. The other groups have the same distributions on both sides. For COUNT, vary one of twelve candidates per product. For COUNT DISTINCT, exclude the companion purchase of the first buyer on both sides, then vary this buyer's other purchase. For SUM, vary a purchase at the cap of 1,000 pence within the first hour group. Use integer reports in pence without binning.

The controlled alternative and control use integer Laplace scales equal to the maximum change and twice that change. Their configured privacy parameters are 1 and 0.5. Test the claim 0.5 at level 0.05. All tools know the affected coordinate and the same pair. Search, probes, training, cutoff selection and confirmation count toward each tool's total.

- StatDP searches for an event with one eighth of the budget per input, rounded down with a minimum of one. Two probes are charged. The fixed-event variant instead splits the calls evenly at a prespecified threshold. Both variants average 200 binomial thinnings. The SciPy hypergeometric tail is checked against the upstream routine with JIT disabled.
- DP-Sniper uses a normalized one-feature logistic classifier. It trains on one eighth of the calls per side, estimates a cutoff on one quarter and splits the rest equally for confirmation. At six calls, two train the classifier, two set the cutoff and two confirm. The two event masses are 0.25 and 0.01. The latter is evaluated only at 6, 256 and 1,024 calls.
- DP-Auditorium uses the two-bin histogram tester at level 0.025 per direction. Its tolerance can preclude rejection at small budgets.
- Nested and Abstention share random masks and reports. A suffix `-rand` indicates that the probability of rejection at the cutoff is integrated over the tie coin. Without that suffix the cutoff is deterministic. For the two unit-change count queries, the rules agree on every prefix.

The main comparison draws 2,048 trials per arm at 6 and 256 calls. Each trial generates a common pool of complete SQL releases for the two inputs. Each method uses its own charged prefix, so methods can allocate calls differently. The other tool budgets use 256 trials per arm. Above 256 calls, the pool is extended by batching independent OpenDP draws on the changed coordinate. Wall-clock timing always executes the full SQL query for each call, with separate runs for each method.

## Output files

| File | Interpretation |
| --- | --- |
| `rates.csv` | Trial counts, power and control rejection as proportions. Multiply by 100 for percentages. |
| `budgets.csv` | For Table 40, use `grid_first80` for all methods. The separate integer-grid checks for Nested and Abstention use `first80` through 256 calls. A blank entry means no crossing in the tested range. |
| `timings.csv` | Median initialization in microseconds and median time for 256 online calls plus scoring in milliseconds over 12 warm runs. The online times exclude catalogue preparation. |
| `sum_check.csv`, `sum_gain.csv` | Independent SUM recheck with 8,192 trials per arm on the affected coordinate. The gain at 256 calls is paired randomized Nested minus randomized Abstention. |
| `abstention_model.csv` | Exact binomial mixture for Abstention, separate from the observed rates. |

The tool grid contains 6, 96, 128, 160, 192, 224, 256, 320, 384, 512, 640, 768, 896 and 1,024 calls. Report first observed crossings with the grid and trial count. These values do not certify a minimum over untested budgets.
