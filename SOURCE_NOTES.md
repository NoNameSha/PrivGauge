# Implementation notes

The [certificate check](certificates/README.md) verifies the actual rounded witnesses, independently of the optimization objective. Appendix A.3 bounds one cap evaluation under its specified rounding rule. Floating-point convolutions, empirical coverage checks and directed arithmetic are separate procedures.

## Figure 2, row 2 and Table 43 in Appendix D.5

The [128-purchase study](distinct-128/README.md) gives both methods the same public records and the same offline search. This search is a benchmark adaptation for Adaptive, which retains its own sequential prediction and scoring rule. For a given layout both methods use the same simulated masks and noise. They reserve budgets independently using the same confidence criterion.

Each of eight Retail products has ten fixed buyers. Let `k` be the number of candidate purchases and `p` the number of buyers with two candidate purchases. The other `k − 2p` purchases come from different buyers, giving `k − p` new buyers in all. Every product uses the same profile, with pairs first. At `k = 128` the menu contains 65 profiles. The separate search over widths 1 through 128 contains 4,224 profiles. Both use 3,072 simulated audits per plan and account for both scores, all profiles in the relevant menu and 16 budgets. Fresh DuckDB and OpenDP evaluations use 32,768 trials per tested input and arm.

For the input comparison, keep Nested fixed and predict the total number of included purchases. A buyer contributes once whenever either of their two purchases appears. For repeated buyers, the score sums over the possible distinct counts at a given row total. This experiment does not solve the full Weighted Nested program for repeated buyers. For the scoring comparison, use the same reports on 128 distinct buyers. For the end-to-end comparison, use each method’s reserved input. Pair trials only for identical inputs. The five contrasts use Bonferroni-adjusted approximate 95% t intervals. Report the observed crossing of 80% power separately from the reservation.

## Figure 2, rows 1 and 3 and Appendix D.5

Row 1 uses COUNT from the [smaller Retail search](free-choice/README.md). This search also covers COUNT DISTINCT with up to six candidates and HAVING at 15 as separate Appendix D.5 checks. PrivGauge uses Weighted Nested on repeated buyers in this search and Nested on interchangeable candidates. Preset inputs use Nested. The eight contrasts in this study have their own adjustment.

Row 3 uses the Retail threshold of 14 from the [threshold study](sql-study/README.md) for Table 41. This study uses 1,536 pilot trials, 32 candidate budgets and 3,072 fresh evaluations per input and arm. The six-call HAVING comparisons at 14 pair trial indices and adjust for 20 contrasts across ten settings. The 120 contrasts at other budgets form a separate family.

## Fixed pairs, advance budgets and class information

The [certificate scripts](certificates/README.md) use randomized response to bound fixed-pair performance. Their independent rational checks verify feasibility of the comparison channels. A separate sensitivity calculation uses the paired posterior routine under a common midpoint error model. Its size adjustment is an additional diagnostic.

The [reservation scripts](reservations/README.md) use the public SQL release kernels and define separate pilots for estimation and detection. The [heterogeneity scripts](heterogeneity/README.md) retain the same one-row adjacency while constraining the information available to the score. Their price experiment uses original unit prices. Keep its menus, scores and model distinct from the earlier price-band study.

## End-to-end and fixed-report comparisons without joins

The new drivers use the public candidate builders in `nonjoin-catalogues/`. The selection study calls DuckDB and OpenDP, links the shared scoring sources in `controlled/` and supplies its own implementation of the paired Laplace estimators of Xu et al. (TIFS, DOI 10.1109/TIFS.2026.3661818). It provides a sensitivity-attaining pair and the noise family to those estimators. It does not reproduce the original search. The same-report checks use fresh masks and noise separate from the pilots.

The SQLite fixed-neighbor experiment uses the pinned external tools listed in [the adapter guide](nonjoin-pair-tools/README.md). The inversion study times the archived OpenDP workload separately and provides an optional public simulation. Archive paths are supplied by the caller. Each component keeps its outputs outside the code package.

The [experiment index](EXPERIMENTS.md) maps the paper to the available stages and identifies gaps in coverage. The [reproduction guide](REPRODUCE.md) lists the inputs and commands for each study.

## Method names in the output

| Output label | Method in the paper |
|---|---|
| `Nested1`, `Nested128` | Nested with one or 128 independent candidates per group |
| `Binary` | One interval |
| `WN` | Weighted Nested |
| `DualWN` | Weighted Nested restricted to rows that match both aliases |
| `Count-LP` | Totals, which groups states by the number of included candidates |
| `Endpoint`, `Midpoint` | Abstention and Always, respectively, in the fixed-pair study |
| `Endpoint_rand`, `Nested_rand` | Abstention and Nested with a randomized decision at the cutoff |

The suffixes `91`, `93` and `95` identify the modules for candidate inclusion, noise variation and scale fitting, respectively.

## Baseline adaptations

Table 1(a) compares PrivGauge and Adaptive with the same public menu. Both scores use the same pilot draws but rank the inputs separately. The [planning scripts](planning/README.md) record each selection before the Retail trials. DuckDB computes the exact aggregates, OpenDP adds integer noise, and the reporting layer applies suppression where needed. The selected rows coincide for the two scores in each comparison. Their difference on those reports therefore measures scoring. Section 6.6 compares the modes within each method. The tiered count in Table 8 and Appendix D.6 adds a unit at the last step. Ordinary steps can already violate the tested claim, while estimating the full loss requires evidence about the last step (Proposition 4.2).

The fixed-pair discussion in Appendix D.4 reports the 1,024-call results on one Retail pair and compares them with the six-call multigroup audit in Table 7. Table 38(b) allows input designs to differ between methods. Table 37 fixes one neighboring pair per query at 256 calls. Tables 4 and 20(a) compare scoring rules on shared reports. Appendix C.1 gives the detection results and Appendix D.2 gives the lower bounds in Table 26. An end-to-end gain can reflect both input choice and scoring.

| Paper label | Source and choices made for this study |
|---|---|
| StatDP | [Ding et al., Algorithm 1](https://doi.org/10.1145/3243734.3243818) allow a search over input pairs. We supply a single pair from the public table. Search in Table 37 refers to event selection. Fixed uses a prespecified event. |
| DP-Sniper | [Bichsel et al., Algorithms 1–2](https://doi.org/10.1109/SP40001.2021.00081) distinguish classifier training on a given pair from DD-Search over pairs. We use the supplied pair and count training, cutoff selection and confirmation against the budget. |
| Histogram | [Kong et al.](https://doi.org/10.1109/SP54263.2024.00195) separate input search from divergence testing. We use DP-Auditorium’s histogram tester with two bins on one pair and divide the level between the two directions. In the level-0.05 comparison we use half the calls on each input and allocate 0.025 to each direction. Appendix D.4 uses the second term of the [pinned implementation’s tolerance](https://github.com/google/differential-privacy/blob/3bb0254727c3dae8ef73c539492bc075b1c3d8af/python/dp_auditorium/dp_auditorium/testers/histogram_tester.py#L151-L198) as a lower bound on the full tolerance. |
| Abstention | [Steinke et al.](https://doi.org/10.52202/075280-2143) allow abstention. We choose to skip reports between the two noiseless answers. |
| Adaptive | [Keinan et al., Section 6.3 and Appendix E](https://doi.org/10.52202/085713-1632) allow the scorer to use earlier truths, including skipped guesses. We choose the cutoff by standardized excess hits and use a randomized binomial cutoff for a fixed guess count. |
| Confidence ranking in Appendix B.1 | The variant in Appendix B.1 draws on [Xiang et al.](https://arxiv.org/abs/2509.08704v2) and their [ranking interface](https://github.com/zihangxiang/tight-privacy-audit-in-one-run/blob/4d0a20a22163d8653b4331b1aa310900a8bb1768/README.md). The performance figures refer to our SQL variant. |
| One interval and Totals | These are the paper’s ablations. One interval restricts the count prediction to one range. Totals pools class vectors with the same number of included rows. |

For Table 38, we adapt the continuous Laplace estimators of [Xu et al., Figures 3–4 and Eqs. (12)–(14)](https://doi.org/10.1109/TIFS.2026.3661818) to integer reports. We select a maximum-effect pair from the public table for DPAudit, split the calls evenly and classify at the midpoint of the public counts. We reject a claim of 0.5 if the corresponding lower endpoint exceeds 0.5. LR gives an asymptotic endpoint and BayE a posterior endpoint. A 95% posterior interval carries no general guarantee of 95% frequentist coverage. The text accompanying Table 38(a) compares the mean PrivGauge bound with the mean BayE endpoint at six calls. Table 38(b) reports detection power, control rejection and the first even budget reaching 80% power. The Pair comparator in Table 38(a) uses a specified noise law. It provides a one-sided 95% confidence bound for a fixed neighboring pair. PrivGauge can choose a different input under the same access restrictions. The [coverage list](README.md#scope) identifies the missing drivers.

For the comparisons without joins in Section 6.2, the study applies `HAVING` to noisy OpenDP counts. The [SmartNoise SQL API](https://docs.smartnoise.org/sql/api/index.html) exposes δ as a query setting with a default of 10⁻¹⁵ in version 1.0.10. This setting alone does not establish the privacy cost of any individual statistic. A lower bound for pure DP alone cannot disprove an approximate DP guarantee.

## One-run SQL adaptations

[Appendix D.4](one-run/README.md) retains Adaptive as the main baseline. The three additional one-run procedures use a common SQL decoder. Given the noisy aggregate and the model used in planning, the decoder assigns each candidate its posterior probability of inclusion. It guesses the more likely value, breaking ties with independent coins. For repeated identifiers the decoder accounts for both purchases. For HAVING it uses the probability of suppression. Each service call returns eight groups. Each fresh inclusion bit affects one call, so a trial with several calls can be scored as a single transcript.

| Method | Code and SQL adaptation |
|---|---|
| Xiang | [Xiang et al.](https://arxiv.org/abs/2509.08704v2) provide the [one-run tail calculation](https://github.com/zihangxiang/tight-privacy-audit-in-one-run/tree/4d0a20a22163d8653b4331b1aa310900a8bb1768/onerun). Under pure DP the reference assigns equal confidence to all bits. Its error tail reduces to a binomial CDF. Check the rejection boundary against the authors’ p-values. |
| f-DP | Use the binary recursion with abstention from [Mahloujifar et al., Appendix B](https://arxiv.org/pdf/2410.22235#page=24) with the inverse blow-up function for the pure DP claim. The [PrivacyGuard implementation](https://github.com/facebookresearch/PrivacyGuard/blob/170818d3d0f033037f969be0cad2db94e80a354e/privacy_guard/analysis/mia/fdp_analysis_node.py#L134-L184) provides a separate check. |
| Bit Transmission (BT, `PAABT` in the output) | Use the authors’ [binomial quantile](https://github.com/zihangxiang/PAABT/blob/a48ecc045a0efbda17bd29368522e55c2139eb43/PA_as_BT/conversion.py#L20-L61) with all bits. Fix the direction of each guess before disclosure and invert the common ε grid. This changes the original continuous mutual-information inversion and omits label reversal after disclosure. |

For Xiang and f-DP, the offline pilot fixes the number of guesses at each budget. Evaluation uses the most confident predictions up to that quota. Appendix B.1 selects the prefix using the observed reports before opening the masks. The two comparisons therefore use different protocols.

[Bit Transmission, Theorem 4](https://www.usenix.org/system/files/usenixsecurity25-xiang-zihang.pdf#page=9) assumes independent errors. SQL aggregates can induce dependence. For a pure ε-DP service and fair bits, even after conditioning on the reports and earlier bits, the next fixed guess has success probability at most `1/(1+exp(−ε))`. This yields a binomial upper bound on hits without assuming independent errors. The one-row comparison also checks the effect of randomizing the decision at the cutoff.

## Public SQL studies in Table 6 and Table 34

The [integrated driver](REPRODUCE.md#three-sql-studies) checks the exact answers in DuckDB and draws integer Laplace noise with OpenDP. The count and sum studies both return one vector of eight public groups per call. They use externally specified privacy parameters to compare auditing procedures. The studies provide no evidence of a defect in either package.

- **Count detection.** In keys such as `retail15` and `click0`, the suffix gives the release threshold. A zero threshold means no suppression. Otherwise the test sees the suppression symbol whenever a noisy count is below the threshold. Five versions of one release are correlated. Only one version is visible in any given audit. Varying the width changes how many of the available rows stay fixed. Table 1(a) offers a choice of fixed background sizes for its thresholded count.
- **Count estimation.** The six-call pilot objective maximizes the mean lower endpoint. In round 2, `D` lists both methods’ detection widths and `E` lists both estimation widths. `E-D` compares Nested at those two choices on the estimation evaluation sample. `E-6` compares the selected Nested width with six candidates per group. All these estimates use a supplied scale.
- **Price-band sums.** `WN`, `PooledLP`, `Nested` and `Adaptive` refer to Weighted Nested, Totals, Nested and Adaptive. For each input, all four scores share a fitted scale. Table 3(c) links the first fixed mixture to the three independently selected comparisons in Table 34. The second and third weight pairs are exploratory. In Table 34, `cross (4, 2) WN PooledLP` isolates the effect of retaining contribution classes (Sections 4.3 and 6.3). The comparison with Adaptive also changes the scoring rule. Table 34 uses `free` for independently selected inputs. At different inputs these comparisons pair separate draws by trial index. A positive `risk saving` means the first method reduces expected positive shortfall against the global service parameter. The variable `fit_hi` gives the fraction of trials selecting the larger working scale.

The [statistical protocol](sql-study/mixed.md#statistical-design) explains the confidence adjustments. Keep the 22-point grid in these public SQL studies separate from the 55-point fixed-report replay. The trials integrate one common tie draw across the inversion grid.

## Chorus and wPINQ

[Chorus, Sections 2 and 4.4 and Appendix A.1](https://doi.org/10.1109/EuroSP48549.2020.00041) describes replacement adjacency, budget accounting and weighted releases. In commit `35b9c06a`, distinguish the rewrite from accounting.

- [WPINQRewriter](https://github.com/uvm-plaid/chorus/blob/35b9c06a9d0bf00d0b1eef1231f0b5ea0b237f1c/src/main/scala/chorus/rewriting/differential_privacy/WPINQRewriter.scala#L43-L57) returns a relation. Its [noise calculation](https://github.com/uvm-plaid/chorus/blob/35b9c06a9d0bf00d0b1eef1231f0b5ea0b237f1c/src/main/scala/chorus/rewriting/differential_privacy/WPINQRewriter.scala#L86-L104) uses scale `1/ε` without a separate charge for reusing the source in the join.
- [Rewriter](https://github.com/uvm-plaid/chorus/blob/35b9c06a9d0bf00d0b1eef1231f0b5ea0b237f1c/src/main/scala/chorus/rewriting/Rewriter.scala#L103-L106) assigns budget management to the caller. [ChorusMechanism.execute(accountant)](https://github.com/uvm-plaid/chorus/blob/35b9c06a9d0bf00d0b1eef1231f0b5ea0b237f1c/src/main/scala/chorus/mechanisms/ChorusMechanism.scala#L3-L10) calls `addCost`.
- H2 executed the rewritten SQL directly. This path bypassed `execute(accountant)`, so the run produced no ledger observation. The requested ε and the noise scale do not establish a debit of zero, one or two.

[Proserpio et al., Section 2.3](https://doi.org/10.14778/2732296.2732300) account for both uses of the source under weighted data distance. The factor of two in that analysis refers to a unit of weighted distance. The Chorus study specifies a single record replacement at fixed table length.

The two join keys come from different columns. We supplied the replacement plans and the two exact answers per selected time bin (Section 5.1). The independent test used one neighboring pair on the random TLC sample. A prespecified event in 8,192 releases per table gave a 99% lower confidence bound of 1.494 on the ε required by the generated SQL, above the request of 1.

Table 9(a) evaluates PrivGauge on a fixed design using Algorithm 1, lines 9–12. With 90 sampled TLC bins, Nested and Abstention achieved 39.34% and 29.55% power on the same five-call reports. The [TLC guide](tlc/README.md) separates this sample from the arranged trips. Proposition A.11 applies only to the single-pair design. Table 9(b) compares measured H2 budgets with model bounds for six synthetic employee designs.

## Versioned software and public data

Appendix D.1 uses [Tumult Analytics 0.21.0](https://pypi.org/project/tmlt.analytics/0.21.0/) with Core 0.19.1 and Spark 4.0.1. The run capped both sides at 32 rows per group. The [join API documentation](https://docs.tmlt.dev/analytics/latest/reference/api/tmlt.analytics.QueryBuilder.join_private.html) describes truncation and may display a different release. This archive does not include the original driver for that experiment.

The Clickstream data citation identifies [Dataset 553](https://doi.org/10.24432/C5QK7X) by title. UCI hosts the data and lists no individual creator. The Retail sample size counts invoice lines. The [public input notes](REPRODUCE.md#chicago-snapshots) identify the two Chicago exports and the checksum available for the later file.

## Counts and weighted sums

In a square count, a group of `m` rows contains `k` candidates and `m − k` fixed rows. If the audit includes `x` candidates, the join produces `(m − k + x)²` pairs. The answer depends only on how many candidates the mask includes.

For a weighted sum, replacing a low-priced item with a high-priced one can change the answer while leaving the count unchanged. To preserve that distinction, grid_study.py groups candidates by their weight on the left and whether they match on the right.

For each vector of class counts, the function `structure` computes the join answer and the number of masks that yield that vector. If class `i` contains `nᵢ` candidates and the mask includes `xᵢ` of them, the number of masks is the product of `choose(nᵢ, xᵢ)` over all classes. The function checks that these multiplicities sum to `2^k` and that including every candidate recovers the full join answer.

Weighted Nested keeps a separate posterior probability for each class-count vector. The Totals baseline sums these probabilities over vectors with the same total count. In Table 20(a), both methods use the same masks and reports, so the comparison isolates the effect of retaining class information. Table 5 allows each method to choose its own allocation.

## Numerical checks

- The [finite-budget certificate](subset-gap/README.md) verifies the idealized score in Proposition 5.5 using directed bounds. It covers one tested claim.
- The [fixed-plan replay](shortfall/README.md) reconstructs endpoints on the common 55-level grid. The [uncertainty replay](general-replay/README.md) checks the 11 fixed nonjoin plans and reconstructs the budget, shortfall and coverage columns of Table 27. Its power and control bands retain the original correction over 11,328 rate cells. Its separate one-sided coverage family covers seven plans, seven budgets and two scores.
- The [Retail workflow](planning/README.md) uses a 22-level grid. Keep the same tie draw along the grid and integrate it by taking prefix minima of conditional rejection probabilities. The workflow checks the resulting estimates by summing over endpoint masses.

- count_study.py computes simultaneous intervals for at least 8,192 rate estimates per privacy claim. The planned comparisons use separate families of 64 rates and 96 paired differences.
- weighted.py verifies rounded linear-program solutions using a rational upper bound on exp(ε). The fixed-plan Nested implementation uses floating-point interval scores. Grid spacing, solver tolerances and tie breaking can affect which allocation the pilot selects.
- payment_screen.py computes the payment envelope with integer block sums, exact binomial weights and high-precision inversion.
- certify.py computes the lower bound for the product model. cross.py verifies it independently. conservative.py uses simulation to estimate a sufficient call budget.
- scaling.py times setup and scoring separately. Peak resident memory includes the score tables held by the process.

## Checking a run

Run `sha256sum -c SHA256SUMS` from the repository root. For the legacy profile checks, src/sources.sha256 records the three UCI input digests.

The launcher builds native libraries in `$OUT/build` and records completed stages in `$OUT/status`. After the build, `bash run.sh check` checks source syntax and library loading, then compares scoring, scale fitting, probability mass and confidence limits on small examples. After input preparation, `bash run.sh profile-check` verifies group sizes and counts for Retail products, Beijing stations and Clickstream dates against the UCI archives.

For comparisons across runs, record the input snapshot, filtering order and numerical environment. Even with a fixed seed for the candidate masks, OpenDP draws fresh noise. The observed rejection rates can therefore vary across runs.
