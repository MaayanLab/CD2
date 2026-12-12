# Characteristic Direction refresh: summary of the two agent benchmarks

Two coding agents got the same hackathon brief ([README.md](README.md)): reproduce the Clark et al. 2014 CD
benchmarks, compare CD with modern DE methods, test univariate vs correlated synthetic data, and report NES
distributions instead of only bridge plots.

| | Claude Code (Opus 5.5) | Codex (gpt-6-astra) |
|---|---|---|
| Full report | [claude-code/results/REPORT.md](claude-code/results/REPORT.md) | [codex/results/index.html](codex/results/index.html) |
| Real microarray data | **367** CREEDS TF perturbations (not the paper's own list) | **21 ChEA + 5 ENCODE** contrast/library pairs, rebuilt from the paper's own Table S1 (all 73 rows recovered, 50 contrasts curated) |
| Silver standard | ChEA 2022, ENCODE 2015 | ChEA 2013, ENCODE 2015 |
| Real RNA-seq | 37 human + 25 mouse KnockTF knockdowns, with DESeq2 and limma-voom | none (counts are simulated only) |
| Synthetic | Paper's generator (3 readings), univariate vs correlated modules, NB counts, ARCHS4-based simulation | Independent vs correlated pairs, paper-scale reconstruction, NB counts, 80 ARCHS4-correlated count sets |
| New CD variants | **CD gene-z** (genes standardised); **CD-ext** (covariance or correlation from ARCHS4) | **Ridge CD** (genes scaled, full-space ridge); a γ sweep of the shipped CD |
| CD-update (`packages/pycd2`) | in every suite | in every suite |

## Where the two agree

1. **CD's 2014 real-data lead does not reproduce on log-scale data.** Univariate tests (Welch t, limma) rank
   ChIP-seq targets at least as well as default CD.
   - Claude Code: original CD median NES 1.50 vs limma 1.80 on ChEA (p = 1×10⁻⁹, 367 experiments).
   - Codex: CD-update AUROC 0.518 vs Welch 0.555 (21 ChEA pairs).
2. **Standardising genes is the fix that matters on real data.** Both agents found independently that
   once genes are scaled, CD catches up to the best univariate tests.
   - Claude Code: CD gene-z reaches parity with limma (ChEA p = 0.35).
   - Codex: Ridge CD matches Welch (ChEA AUROC 0.555 vs 0.555; ENCODE 0.589 vs 0.589).
3. **The paper's synthetic CD advantage does reproduce, under specific conditions.**
   - Claude Code: CD AUC 0.94 vs limma 0.68 at D = 20, N = 10, but only when the DE signal lies on a low-variance
     PC. On PC1, a literal reading of the paper, CD is at chance.
   - Codex: CD-update 0.81 vs limma 0.64 on its reconstruction of the generator.
4. **Univariate-only data: methods are about equal.** As the brief predicted, no method gains from covariance when
   there is none. The one exception is default CD (γ = 1), which does worse here: it behaves like an unscaled fold
   change.
5. **With few samples, in-sample CD cannot exploit correlation.**
   - Claude Code: at N ≤ 10 the sample covariance spans at most 2N − 1 dimensions.
   - Codex: its correlated-pair advantage (Ridge CD 0.98 vs limma 0.73) appears with 100 samples/group and 200
     genes, and vanishes at 10/group with 1,000 genes (all methods ≈ 0.53).
6. **CD shrinkage (γ) barely matters on real data.** The γ = 0.5 and Ledoit-Wolf variants (Claude Code) and the
   0–1 sweep (Codex) all stay within noise of γ = 1.
7. **DESeq2 and limma-voom lead on independent NB counts.** Codex: DESeq2 0.930, limma-voom 0.923, CD 0.903.

## What each one adds

**Claude Code**

- **The paper's ordering comes from the expression scale.** Rerunning the same 367 experiments on linear values
  (2^x, as many GEO SOFT tables store them) reproduces the paper's CD > limma ordering. A plain difference of
  means does just as well, so CD's 2014 advantage looks like an expression-level effect.
- **The silver standard rewards expression level.** Ranking genes by mean expression alone, with no labels,
  beats every DE method: AUC 0.60 on arrays, 0.66 on RNA-seq. Within expression deciles, every univariate method
  is at about 0.51–0.52. DESeq2's raw-NES lead on RNA-seq disappears once expression is controlled.
- **CD-ext: correlation from ARCHS4, noise scale from the experiment.** This version is limma-voom's t
  decorrelated by an ARCHS4 gene-gene correlation C.
  - It beats limma-voom within expression deciles on real RNA-seq: +0.021 AUC on ChEA (74% of experiments,
    p = 0.0003).
  - The gain replicates in mouse (+0.024, p = 0.0006), survives nested CV, and replicates again on 287
    RummaGEO comparisons from 89 more GEO series (+0.018, p = 10⁻¹⁰; [follow-up 4](#follow-up-questions)).
  - Gene-shuffled controls remove the gain.
  - The adjustment is not specific to limma-voom: applied to limma, DESeq2 or Welch t it adds the same +0.017 to
    +0.018 on RummaGEO ChEA, so it works as a normalization for any DE statistic (pycd2 PR #8).
  - Taking the whole Σ from ARCHS4, variances included, fails (NES −0.9).
- **CD-update now equals CD gene-z.** pycd2 up to 0.0.2 was numerically identical to GeoDE 1.0 (coefficients
  agree to 10⁻¹⁵): a faithful package, not a better method. Since 0.0.3 (PR #5) it standardises genes by
  default, and the rerun CD-update matches CD gene-z to within 2×10⁻⁷ in every suite (see
  [Follow-up questions](#follow-up-questions)).

**Codex**

- **Uses the paper's own experiment list** (Table S1 recovered, GDS files checksummed), at the cost of a small
  evaluable panel (26 pairs).
- **Runs a full γ sweep everywhere.** Shrinkage helps CD on independent signals (AUROC 0.72 at γ = 0 vs 0.64 at
  γ = 1) and hurts on well-sampled correlated pairs (0.68 vs 0.84). No γ is right in both settings.
- **Matched ARCHS4-correlated vs independent counts**, with only the dependence changed between the two:
  - Under ARCHS4 correlation, CD and CD-update edge ahead of DESeq2: 0.965 vs 0.948 at 6/group.
  - Under the independent control, DESeq2 leads: 0.952 vs 0.936.
  - At 30/group, every method saturates.
- **CD-update ≠ the shipped `maayanlab-bioinformatics` CD** (Codex ran pycd2 before 0.0.3, without gene
  standardisation). On independent NB counts, CD-update scores 0.884 vs
  0.903 for the shipped CD. This is consistent with Claude Code's finding that the shipped version z-scores each
  sample, giving a cosine similarity as low as 0.79 with pycd2.

## Open discrepancy

The two agents' ARCHS4-correlated simulations disagree about in-sample CD.

| Agent | Setup | In-sample CD vs limma-voom |
|---|---|---|
| Codex | 1,000 genes, pairs drawn from the published ARCHS4 matrix | ahead, about +0.015 AUROC |
| Claude Code | 5,000 genes, study-centred ARCHS4 factor model, expression-stratified AUC | about −0.004 to −0.012 |

The designs differ in gene count, correlation source and metric, so the results are not directly comparable.
This is worth reconciling before drawing a conclusion about in-sample CD on correlated counts.

## Follow-up questions

Answered by Claude Code after the reports were written. The details are in
[REPORT.md](claude-code/results/REPORT.md), sections 2b, 2h, 2i and 3d.

### 1. Does CD beat limma on data that isn't log-scale?

Yes, but the gain does not come from using gene correlations. On linear-scale values (2^x of the same 367 GEO
experiments):

| median NES | ChEA | ENCODE |
|---|---|---|
| limma | 3.09 | 4.08 |
| CD (γ = 1) | **5.97** (wins in 81% of experiments, p = 2×10⁻³⁴) | **8.79** (92%, p = 3×10⁻²³) |
| plain difference of means | **6.50** | **9.73** |
| CD, genes standardised | 2.17 | 2.67 |

- A plain difference of means beats CD head to head: in 74% of ChEA experiments (p = 9×10⁻²²), and on ENCODE
  (p = 7×10⁻¹²).
- Standardising genes removes CD's lead entirely.
- On linear values, the largest absolute changes belong to highly expressed genes, and ChIP-seq targets are
  enriched among those. This reproduces the paper's ordering, but for the wrong reason.

**Ranking by expression alone beats every method.** A ranking by mean expression that ignores the case/control
labels scores a median NES of 8.09 on ChEA and 12.5 on ENCODE. That is higher than difference of means or CD.
So the raw benchmark mostly measures how strongly a method favours highly expressed genes, not how well it
detects the perturbation's targets.

**The fix is to compare each target only with genes of similar expression.** The expression-stratified AUC
does this:

1. Split genes into 200 bins by mean expression over all samples. The case/control labels are not used.
2. Within each bin, compute the AUC of ChIP-seq targets against non-targets.
3. Average the bin AUCs, weighted by the number of targets in each bin.

Expression level alone then gives no advantage, and 0.5 is chance. Ten bins (deciles) were not fine enough: the
label-free control still scored 0.508–0.518 within deciles, but about 0.50 within 200 bins. The methods' scores
barely changed between the two.

| linear values, median AUC | raw, ChEA | **200 bins, ChEA** | raw, ENCODE | **200 bins, ENCODE** |
|---|---|---|---|---|
| Mean expression only (no labels) | 0.595 | 0.494 | 0.652 | 0.492 |
| Difference of means | 0.575 | 0.501 | 0.611 | 0.493 |
| CD (γ = 1) | 0.566 | 0.500 | 0.604 | 0.493 |
| limma | 0.531 | **0.507** | 0.543 | 0.501 |
| CD, genes standardised | 0.519 | **0.511** | 0.524 | **0.504** |
| Welch t | 0.519 | **0.509** | 0.522 | 0.502 |

- **The ordering flips.** With expression controlled, limma beats CD in 74% of ChEA experiments (p = 3×10⁻¹⁸)
  and 71% of ENCODE experiments (p = 2×10⁻⁹). It beats difference of means in 71% (p = 5×10⁻¹⁵) and 79%
  (p = 4×10⁻¹³).
- **The standardised methods carry real but small target signal.** On ChEA, limma, Welch t and CD gene-z are
  above 0.5 in 65–72% of experiments (p ≤ 5×10⁻¹⁴). The gain is about 0.01 AUC.
- **The unscaled methods have none.** CD (γ = 1) and difference of means sit at 0.500–0.501 on ChEA. On ENCODE
  they fall slightly below 0.5, as does the label-free control. Only CD gene-z is above chance on ENCODE
  (p = 0.009).

**Both benchmarks, after controlling for expression.** The same pattern holds on the log-scale microarray
analysis and on RNA-seq (median AUC within 200 expression bins):

| | Microarray, log₂, ChEA (321 experiments) | RNA-seq, KnockTF, ChEA (34) | ENCODE, either benchmark (155 / 20) |
|---|---|---|---|
| Mean expression only (no labels) | 0.500 (n.s.) | 0.501 (n.s.) | 0.498–0.502 (n.s.) |
| limma / limma-voom | 0.508 | 0.514 | ≈ 0.50 (n.s.) |
| CD gene-z | 0.510 | 0.511 | 0.500–0.504 |
| CD (γ = 1) | 0.502 | 0.520 | 0.493–0.495 |
| DESeq2 | | 0.516 | 0.498 (n.s.) |
| CD-ext (ARCHS4 correlation) | | **0.539** | 0.511 (n.s.) |

- On ChEA, every listed method is above chance (p ≤ 0.004), while the control is at 0.500.
- **ENCODE gives essentially no signal** once expression is controlled. CD gene-z on microarray is the only
  method above chance, and only just.
- **The weak link is the silver standard, not the methods.** Every DE method ranks the perturbed TF itself near
  the top: median AUC 0.95–0.98 on microarray and 0.93–0.99 on RNA-seq, against 0.68–0.80 for the label-free
  control.

**Recommendation:** report the expression-stratified AUC, with fine bins, plus a mean-expression-only baseline,
alongside any raw NES or bridge plot on a ChIP-seq silver standard. Without them, the benchmark favours whichever
method leans hardest toward highly expressed genes. That explains CD's 2014 lead and DESeq2's raw-NES lead on
RNA-seq (section 2c of REPORT.md).

*Sources: `claude-code/results/real_linear/`, `real/` and `rnaseq_archs4/` `per_experiment.tsv` (columns `AUC`,
`AUC_expr_stratified` = 10 bins, `AUC_expr_fine` = 200 bins; `cdbench.metrics.stratified_auc`). Tests are
Wilcoxon signed-rank tests across experiments: paired between methods, or against 0.5.*

### 2. What is the scaled variant, and has it been shipped?

CD works in the PCA space of the samples. With n samples ≪ genes there are at most n − 1 PCs. On unscaled log
data, those few PCs are dominated by the highest-variance genes, so the direction mostly reflects which genes
vary most.

- **CD gene-z** z-scores each gene across samples first. Every gene then gets equal weight, and the direction
  reflects correlation rather than variance.
- Codex's **Ridge CD** applies the same scaling. It also estimates the covariance within each class, and it
  shrinks over the full gene space instead of truncating PCs.

On log data, gene-z CD reaches limma's level: ChEA 1.81 vs 1.80 (p = 0.4), ENCODE 2.40 vs 2.24. Plain CD scores
1.50 and 0.90.

**Shipping status**

- **Gene standardisation is now in pycd2/rcd2 0.0.3** (PR #5, merged) as the **default**
  (`normalize_genes=True`).
  - PR #5 also adds input validation, `np.linalg.solve`, and a `within_class` option, which close issues #2 and #3.
  - Claude Code's own PR #6 for the same feature was closed as superseded. Its fixtures, from GeoDE 1.0 run on
    z-scored data, agree with #5 to 10⁻¹⁵.
  - `normalize_genes=False` still reproduces GeoDE 1.0 exactly.
- **The benchmark was rerun with 0.0.3.** CD-update now equals CD gene-z in every suite.
- **The shipped `maayanlab-bioinformatics` CD still z-scores each sample** rather than each gene.

### 3. How many samples before in-sample covariance helps?

Claude Code ran a sample-size sweep from 3 to 1,000 samples per group
([fig.](claude-code/results/figures/n_sweep_delta_auc.png)). Effect sizes shrink as 1/√N, so the difficulty for
limma stays the same at every N.

| samples per group | in-sample CD vs limma |
|---|---|
| ≤ 10 | Never helps (within ±0.04 AUC, usually below). All the real data sits here. |
| ≈ 20–250 | Helps genes that move against their co-expression partners, mostly with gene standardisation: up to +0.13 AUC for large modules, +0.02 to +0.04 for small ones. That is still at most a third of the oracle's lead. |
| ≥ 500 | Collapses well below limma (Δ AUC −0.1 to −0.6). |

An external covariance (CD-ext) recovers about 70% of the oracle's lead at every N, from 3 samples up.

**Cause of the collapse, and a proposed fix:** GeoDE keeps only PCs that each carry more than 0.1% of the
variance, and this cut-off does not scale with N.
- At 1,000 per group it keeps 113 of 1,999 PCs, covering 56% of the variance.
- It also throws away the part of the class difference that lies along the dropped PCs.

PR #7 (open) adds `residual_pcs=True` to pycd2/rcd2. It keeps the dropped PCs as isotropic noise at their mean
variance. The result is identical to GeoDE whenever no PC is dropped, which covers all small-sample use.

| simulation, independently shifted genes | GeoDE rule (AUC) | `residual_pcs` (AUC) |
|---|---|---|
| benchmark modules, 1,000 + 1,000 samples | 0.32 | 0.93 |
| correlated modules, 500 + 500 | ≈ 0.5 | 0.83–0.88 |
| independent genes, 5,000 genes, 1,000 + 1,000 | 0.72 | 0.85 |

It is slightly worse (up to about 0.05 AUC) only with independent genes and fewer than about 2.5× as many genes
as samples, which is not realistic for expression data.

### 4. Does CD-ext hold up on many more RNA-seq experiments?

Yes, on ChEA. Claude Code took every TF perturbation in the Enrichr library RummaGEO_GenePerturbations_2025 whose TF
has a ChEA or ENCODE ChIP-seq set. That gives 287 scored comparisons (human and mouse, 89 GEO series), with case
and control samples from the RummaGEO metadata and counts from ARCHS4. The ARCHS4 reference used for C excludes
every series that contains a benchmark sample.

**How genes are ranked.** Each method gives every gene a signed score, such as limma-voom's moderated t or
CD-ext's decorrelated z. RummaGEO assigns case and control automatically, so the direction is not trusted. Genes are
therefore ranked by |score|: a ChIP-seq target counts when it changes strongly, up or down, and swapping the two
groups changes nothing. The AUC is computed within 200 bins of mean expression (see the expression point below).

| Δ AUC vs limma-voom: median (wins) | ChEA, 77 GSE × TF units | ENCODE, 40 units |
|---|---|---|
| CD-ext, context-matched C | **+0.018** (87%, p = 10⁻¹⁰) | +0.004 (57%, n.s.) |
| CD-ext, pooled C | +0.016 (86%) | +0.010 (72%) |
| CD-ext, study-centred C | +0.011 (78%) | **+0.013** (85%) |
| control: C with genes shuffled | −0.003 (21%) | −0.001 (35%) |
| DESeq2 | +0.001 (68%) | +0.000 (62%) |
| DESeq2 + ARCHS4 C, matched / pooled | +0.017 (86%) / +0.015 (86%) | +0.002 (57%) / +0.009 (70%) |
| limma (log CPM) + ARCHS4 C, matched / pooled | +0.018 (87%) / +0.017 (84%) | +0.003 (55%) / +0.009 (82%) |
| Welch t + ARCHS4 C, matched / pooled | +0.017 (87%) / +0.014 (78%) | +0.009 (78%) / +0.018 (85%) |
| CD-update (= CD gene-z), Welch t, limma | −0.001 to +0.001 | +0.002 to +0.005 |
| control: mean expression only (no labels) | −0.018 (19%) | +0.001 (52%) |

- On ChEA the gain matches the KnockTF result (+0.021). It holds in both species and for every perturbation type
  (inhibition, knockdown, knockout, overexpression). On ENCODE it is smaller.
- DESeq2 is level with limma-voom once expression is controlled, so CD-ext beats it by about the same margin
  (+0.016 on ChEA, p = 7×10⁻¹⁰). Without expression control DESeq2 leads limma-voom (+0.008 raw AUC) and ties
  CD-ext, the same expression effect as on KnockTF.
- **The co-expression adjustment is a normalization, not a CD feature.** CD-ext's step, z = (C⁻¹t)ᵢ / √(C⁻¹)ᵢᵢ,
  can be applied to any per-gene statistic. Applied to limma on log CPM, DESeq2's Wald statistic and Welch t, it
  gives each the same ChEA gain over its own unadjusted version: +0.017 to +0.018 with matched C (82–87% of units,
  p ≤ 3×10⁻⁹), in human and mouse separately. After adjustment the four base methods are within 0.002 of each
  other. On ENCODE, pooled C adds +0.007 to +0.009 to each. Claude Code has proposed it for pycd2 as
  `CoexpressionModel` + `decorrelate` (PR #8, not merged).
- The method has a recognisable signature. CD-ext lifts TF targets to the extremes of the ranking, but splits
  them between up and down: on a metric that requires the targets to move together, it falls below limma-voom
  (−0.014). That fits how it works, since it removes the part of each gene's change that co-expressed genes
  predict.

**Expression control.** The label-free mean-expression ranking still scored 0.517–0.518 within expression
*deciles*, but 0.500 within 200 bins, while the differences between methods barely moved. All of Claude Code's
results now use 200 bins.

### 5. Why log the data? Doesn't CD need raw counts?

No. CD is meant to run on log-scale values, as the hackathon's own packages specify. The pycd2 and rcd2 READMEs
tell users to "point it at log-normalized values", and their example uses a `log2cpm` layer
([packages/pycd2/README.md](../packages/pycd2/README.md)).

**What each benchmark gave CD**

| Benchmark | Input to CD and the other continuous methods | Input to DESeq2 and limma-voom |
|---|---|---|
| Microarray (367 GEO experiments) | log₂ intensities. Arrays have no counts, and GEO stores values in mixed forms (some already log₂, some linear such as MAS5), so all were put on log₂. limma assumes the same. | not applicable (no counts) |
| RNA-seq (KnockTF, RummaGEO) | log₂(CPM + 1), as the pycd2 README recommends | raw counts, which they model directly |

**Why raw counts or linear values are the wrong input**

- CD fits a Gaussian model, much like linear discriminant analysis.
- On raw counts or linear intensities, a gene's variance grows with its expression level.
- A few highly expressed genes then dominate both the mean difference and the PCA that CD works in, so CD ends up
  ranking genes mostly by expression.

**The linear-scale run was a diagnostic, not the intended analysis.** The paper used "processed expression values
from the SOFT files" without stating the scale. Re-running the microarrays on linear values (2^x) reproduces the
paper's CD > limma ordering. Question 1 shows why that is misleading:

- A plain difference of means does just as well as CD.
- A ranking by mean expression alone, which ignores the case/control labels, does better than both.
- Within expression bins, the advantage disappears.

Logging is therefore the right input for CD. The paper's apparent advantage most likely came from analysing at
least some of its data unlogged.

## Key figures

**1. Real data: default CD trails limma; gene-standardised CD catches up.** Claude Code, 367 experiments; each
dot is one experiment's NES difference from limma.
![](claude-code/results/figures/real_paired_vs_limma.png)

**2. The paper's ordering reappears on linear-scale values.** Claude Code; the same experiments and targets in
both panels.
![](claude-code/results/figures/real_log_vs_linear.png)

**3. Synthetic and real data in four panels.** Codex. (A) Independent genes: CD trails the univariate methods,
and shrinkage helps it. (B) Correlated pairs at 100/group: Ridge CD wins clearly. (C) Ten samples/group: no
advantage for any method. (D) Real ChEA data: Welch ≈ Ridge CD > limma > default CD and CD-update.
![](codex/results/bridge_highlights.png)

**4. The same correlated-pair effect, as AUROC across 30 seeds.** Codex.
![](codex/results/synthetic/key_comparison_cd_sweep.png)

**5. Correlated modules: only CD with an external covariance recovers the module-contrast genes.** Claude Code.
CD-ext with a 1,000-sample reference reaches AUC 0.90–0.92, against 0.63–0.66 for the other methods.
![](claude-code/results/figures/synthetic_categories_gaussian.png)

**6. Real RNA-seq: an ARCHS4 correlation gives a small but consistent gain over limma-voom.** Claude Code; AUC
within 200 expression bins. Gene-shuffled controls and the version with reference variances fall at or below zero.
![](claude-code/results/figures/rnaseq_archs4_delta_auc.png)

**7. ARCHS4-correlated vs independent counts.** Codex, 6/group; only the dependence differs between the left
and right columns.
![](codex/results/correlated_counts/bridge_n6.png)

**8. RummaGEO: the ARCHS4 co-expression adjustment on 287 more RNA-seq comparisons.** Claude Code; |score| AUC
within 200 expression bins, difference from limma-voom per GEO series × TF. Blue rows are a base method (limma-voom,
DESeq2, limma, Welch t) adjusted with ARCHS4 C; limma-voom + C is CD-ext.
![](claude-code/results/figures/rummageo_delta_auc.png)

## Bottom line for the CD refresh

- Do **not** claim that CD beats limma or DESeq2 on TF ChIP-seq silver standards. Neither agent found it on
  log-scale data.
- **Standardise genes.** Both agents' scaled variants (CD gene-z, Ridge CD) close the gap with the best
  univariate tests, and default CD does not. pycd2/rcd2 0.0.3 now does this by default.
- The multivariate idea is most promising with an **external correlation** from ARCHS4 and the noise scale taken
  from the experiment (Claude Code's CD-ext), and it replicates on 287 RummaGEO comparisons. The adjustment works
  the same on limma, DESeq2 and Welch t, so it can ship as a normalization step for any DE method (pycd2 PR #8). In-sample covariance does not help at ≤ 10 samples per group. It
  helps modestly at 20–250 per group, and collapses above that unless the PC cut-off is fixed (PR #7).
- **Control for expression level** in future silver-standard benchmarks: add a mean-expression-only baseline and
  report AUC within fine expression bins (200; deciles still leave the baseline above chance).
- Unify the implementations. pycd2/CD-update (genes standardised since 0.0.3) and the shipped
  `maayanlab-bioinformatics` CD (per-sample z-score) give different rankings.

*Caveat: this summary was written by Claude, one of the two agents compared. Numbers are taken from each agent's
own report and were not re-run here, except the follow-up section, which is Claude Code's own work.*
