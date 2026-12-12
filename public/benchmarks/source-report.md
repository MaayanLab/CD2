# Refreshing the Characteristic Direction: benchmark report

*2026 Ma'ayan Lab Holiday Hackathon.* Code and instructions to reproduce: [benchmark/claude-code/README.md](../README.md).

## TL;DR

1. **Real data (367 GEO TF perturbations, 5× the paper's 73):** the original CD (γ = 1, GeoDE 1.0
   semantics) does **not** reproduce its 2014 lead. It ranks ChIP-seq targets *worse* than limma,
   Welch's t and SAM, and only slightly better than raw fold change. Paired Wilcoxon p < 10⁻⁷ vs limma on both
   ChEA and ENCODE.
2. **Why the curves don't match the paper: the expression scale, not the code.** The authors' own R code
   (GeoDE on CRAN) matches mine, and sampling noise is ruled out (2,000 random subsets of 73 experiments: CD beats
   limma in ≤ 0.1%). But ChIP-seq targets are highly expressed genes: ranking by **mean expression alone** scores
   AUC 0.60, better than any DE method. Re-running on **linear** values (2^x, as many GEO SOFT tables are stored)
   reproduces the paper's ordering: CD > limma > (ratio) fold change, with CD about 2× limma. On linear data, CD
   and a plain difference of means both favour high-expression genes, so the paper's CD advantage looks like an
   expression-level effect rather than a multivariate one (section 2b).
3. **Standardising genes helps on log data.** Neither the original R code nor the Python port standardises genes,
   so CD behaves like a fold change. Standardising each gene first ("CD gene-z") brings CD level with limma
   (ChEA p = 0.35, ENCODE p = 0.03 in favour of CD gene-z). It still does not clearly beat the univariate methods.
4. **Synthetic data, the paper's generator:** CD's big win (paper Fig. 7) reproduces, **but only when the DE
   direction sits on a low-variance principal component.** Read literally, the paper puts the DE vector on PC1;
   there CD is at chance (AUC ≈ 0.51) and fold change wins.
5. **Synthetic data, univariate only:** as hypothesised, every method performs about the same (AUC 0.87–0.88 at
   N = 10 for limma / t / CD gene-z). CD (γ = 1) tracks logFC.
6. **Synthetic data, correlated genes:** with N = 3–10 samples, in-sample CD **cannot** see co-expression
   structure. Its covariance is confined to the ≤ 2N − 1 dimensional span of the samples, so it misses the planted
   correlated DE genes just as limma does. A *refreshed* CD that takes its covariance from an external compendium
   ("CD-ext") recovers them: AUC 0.90–0.92 vs ≈ 0.63–0.66 for limma at N = 10. It is no worse on ordinary DE genes.
   On real microarrays, CD-ext with a modest per-platform compendium (≤ 1,025 samples) did not yet help (see below).
7. **NES distributions** (item 4) make the real-data differences visible per experiment rather than as one pooled
   curve. Effects are small relative to experiment-to-experiment spread. A ChIP-seq silver standard gives a
   median AUC of only ≈ 0.52 for *every* method.
8. **RNA-seq with DESeq2 (37 KnockTF TF knockdowns/knockouts):** DESeq2 ranks ChIP-seq targets highest of the
   univariate methods (ChEA median NES 5.5 vs 4.9 for limma-voom and 5.0 for limma, 3.2 for CD; 76% of experiments
   vs limma-voom, p = 0.0003). But ranking by **mean expression alone** beats every method by far (AUC 0.66), and
   **within expression deciles the univariate methods all fall to AUC 0.49–0.52**. DESeq2's lead, like CD's lead
   on linear data, tracks how strongly a method favours highly expressed genes (section 2c).
9. **ARCHS4 covariance on RNA-seq (37 KnockTF experiments):** the external covariance helps, but only once the
   noise scale comes from the experiment. Taking Σ wholesale from ARCHS4 (variances included) ranks ChIP targets
   *below* random. Taking only the gene-gene **correlation** from ARCHS4 and the per-gene scale from limma-voom
   (CD-ext = limma-voom t decorrelated by C; identical to limma-voom when C = I) beats limma-voom within
   expression deciles on both standards. The best version uses C from the 150 ARCHS4 studies most similar to the
   experiment: ΔAUC +0.021 on ChEA (74% of experiments, p = 0.0003) and +0.010 on ENCODE (75%, p = 0.04).
   Shuffling C's gene labels removes the gain, so it comes from real co-expression. The effect is small, and on
   raw NES (dominated by expression level) no variant beats limma-voom significantly (section 2d).
10. **Follow-ups (sections 2e, 2f, 3c):**
    - **Tuning:** nested leave-one-experiment-out CV over factor count and number of matched studies finds
      nothing better than the defaults (50–150 matched studies, as many factors as the reference supports).
      The held-out gain is unchanged: ChEA +0.022, ENCODE +0.020, p ≤ 0.0003.
    - **Mouse:** a separate mouse ARCHS4 reference and 25 curated mouse experiments replicate the ChEA gain
      (matched C +0.024, 83% of experiments, p = 0.0006). ENCODE is positive but not significant (16 experiments).
    - **Simulation on real ARCHS4 co-expression:** C comes from studies disjoint from those generating the data.
      CD-ext ties when there is no co-expression (at a cost of ≈ 0.01) and gains +0.013 to +0.023 when planted
      genes move against their co-expression partners. The oracle C gains +0.07, so there is headroom. The
      simulation also reproduces the noise-scale failure of reference variances: about half of their top 200
      genes are lowly expressed, vs 10% for CD-ext.
    - **Packaging:** CD-ext is in the local `maayanlab-bioinformatics` clone with tests, uncommitted.
11. **Sample size (section 3d):** in a simulation that keeps limma's difficulty fixed, in-sample covariance
    never helps at N ≤ 10 per group. It helps structured signal from about N = 20–50, mainly with gene
    standardisation, and GeoDE's 0.1%-variance PC rule makes CD collapse at N ≥ 500. An external Σ helps at every N.
12. **CD-update (`packages/pycd2` 0.0.3, section 2g)** now standardises genes by default, so it gives exactly the
    same results as CD gene-z (γ = 1) in every benchmark: level with limma on arrays, not better. With
    `normalize_genes=False` it is the original GeoDE 1.0 CD. The external-correlation adjustment (CD-ext) is
    proposed for it as `pycd2.CoexpressionModel` / `pycd2.decorrelate` in PR #8 (not merged).
13. **Expression control (section 2h).** Every benchmark now has a label-free "mean expression only" baseline and
    an AUC computed within 200 expression bins. Deciles were not fine enough: the baseline still scored 0.517
    within deciles on ENCODE arrays. Within 200 bins it scores 0.500, while the method differences survive: on
    arrays CD gene-z and Welch t lead limma slightly and the original CD trails it; on RNA-seq CD-ext (matched C)
    still gains +0.021 AUC over limma-voom (human ChEA, p = 0.0004; mouse ChEA +0.022, p = 0.0006).
14. **RummaGEO (section 2i): the CD-ext gain replicates on 287 more RNA-seq comparisons** (89 GEO series, human
    and mouse, with a leak-free ARCHS4 reference). Genes are ranked by |score| because the direction of these
    signatures is unknown. Within 200 expression bins, matched-C CD-ext beats limma-voom on ChEA by +0.018 AUC
    (87% of 77 GSE × TF units, p = 10⁻¹⁰), in both species and every perturbation type, and DESeq2 by +0.016. On ENCODE the gain is
    smaller (+0.010 to +0.013 with pooled or study-centred C). Gene-shuffled C gives nothing. CD-ext does *not*
    keep a TF's targets moving in one shared direction: it lifts them to the extremes but splits them between up
    and down.
15. **The ARCHS4 adjustment is a normalization, not a CD feature (section 2i).** Applied to limma (log CPM),
    DESeq2's Wald statistic or Welch t, the same conditional z gives the same ChEA gain over each base method
    (+0.017 to +0.018 with matched C, 82–87% of units, p ≤ 3 × 10⁻⁹; human and mouse each +0.014 to +0.019).
    After adjustment all four land within 0.002 of one another, so the choice of base method no longer matters.

## 1. What was reproduced

| | Clark et al. 2014 | This benchmark |
|---|---|---|
| Expression data | 73 GEO microarray TF perturbations, ≥ 3 vs ≥ 3 | **367** CREEDS-curated GEO microarray TF perturbations (228 series, 129 TFs, 19 platforms, human + mouse), ≥ 3 vs ≥ 3 |
| Silver standard | ChEA, ENCODE ChIP-seq; TF itself; PPI | ChEA 2022 (ChIP-seq terms only, union per TF), ENCODE TF ChIP-seq 2015, the perturbed TF itself |
| RNA-seq | one study (DLBCL STAT3), CD vs DESeq | **37** KnockTF human TF knockdown/knockout RNA-seq experiments (35 series, 27 TFs), ARCHS4 counts (NCBI GEO for 4); DESeq2 (pydeseq2) and limma-voom vs the others on log₂ CPM |
| Methods | fold change, Welch t, SAM, limma, CD (γ = 1) | same, plus CD variants (γ = 0.5, Ledoit-Wolf γ, gene-standardised, external covariance), limma-voom and DESeq2, and a mean-expression negative control |
| Evaluation | pooled scaled-rank CDF, D(r) − r | same (Fig. 1), plus per-experiment NES / AUC distributions and paired tests |
| Synthetic | p = 10⁴, n_d = 2000, Δ = 0.3, D ∈ {10, 20}, N ∈ {3, 10}, 10 reps, ROC | same generator and grid, plus univariate, correlated-module and negative-binomial count scenarios |

All methods run in Python (pylimma for limma/voom, pydeseq2 for DESeq2), so no R is needed. Genes are ranked
two-sided by |score|, because TF targets can go up or down.

## 2. Real data

![Fig 1](figures/real_bridge_curves.png)

**Fig. 1: the paper's view.** D(r) − r for silver-standard genes pooled over all experiments. Welch t, limma and
CD gene-z lead, and the original CD (γ = 1) sits near logFC. The perturbed TF itself is ranked near the top by
every method (median AUC 0.95–0.98), as in the paper's Fig. 5a.

![Fig 2](figures/real_nes_distributions.png)

**Fig. 2: NES distributions (item 4).** One NES per experiment: an unweighted (KS) running-sum ES of the TF's
ChIP-seq target set in the |score|-ranked list, normalised by the mean same-signed ES of 1,000 random sets of the
same size. Unweighted so methods whose scores live on different scales are compared on ranks only. The spread
within a method dwarfs the differences between methods.

![Fig 3](figures/real_paired_vs_limma.png)

**Fig. 3: paired comparison to limma.** Each dot is one experiment. Black bar = median difference; the text gives the
win rate and the Wilcoxon signed-rank p.

| ChEA 2022 (321 experiments) | median NES | experiments with p < 0.05 | wins vs limma | Wilcoxon p vs limma |
|---|---|---|---|---|
| Welch t | 1.80 | 60% | 60% | 0.001 (better) |
| **CD gene-z (γ = 1) = CD-update** | **1.81** | 59% | 53% | 0.35 |
| limma | 1.80 | 58% | — | — |
| SAM | 1.69 | 56% | 52% | 0.72 |
| logFC | 1.61 | 54% | 40% | 3 × 10⁻⁵ (worse) |
| **CD (γ = 1), original** | **1.50** | 51% | 36% | 1 × 10⁻⁹ (worse) |
| CD-ext (platform compendium)* | 1.58 | 54% | 39% | 8 × 10⁻⁸ (worse) |

\* CD-ext runs only where the platform has a reference compendium of ≥ 150 samples: 259 of the 321 ChEA
experiments. Win rate and p are against limma on those same 259 (limma median NES there: 1.84). See "CD-ext on
real data" below.

ENCODE (155 experiments) gives the same ordering: original CD median NES 0.90 vs limma 2.24, p = 8 × 10⁻⁸, and
CD-ext 1.16 vs limma 2.24 on its 123 experiments (p = 8 × 10⁻⁷). Full table:
[tables/real_summary.tsv](tables/real_summary.tsv).

**Shrinkage barely matters.** Consistent with the paper's remark, γ = 0.5 and an analytic Ledoit-Wolf γ land
within 0.3 median NES of γ = 1 and stay well below limma. Note that CD at γ = 0 *is* the fold change (unit test `test_cd_gamma0_is_fold_change`).

### Implementation note: gene standardisation

The authors' R code (`chdirSig` in GeoDE 1.0 on CRAN) calls `prcomp` with the default `scale. = FALSE`, and the
Python `chdir` package does no scaling either, so the published method never standardised genes. My
`CD (γ = 1)` follows that code. In `maayanlab_bioinformatics/dge/characteristic_direction.py` (inherited from
geode) a comment says *"standardize for each genes across samples"*, but `scipy.stats.mstats.zscore(data)` on a
genes × samples matrix z-scores **each sample** (axis 0). That makes little difference to the result: the library's
CD and mine agree (r = 0.9994). The comment is misleading, though, and gene standardisation (`axis=1`) is what
lifts CD to parity with limma on log data, so it is worth exposing as an option.

### 2b. Why these curves don't match the paper's Fig. 5

The paper reports CD > limma > SAM > Welch t, with fold change failing. On log data I get Welch t ≈ limma >
SAM > fold change ≈ CD. I tested four explanations:

1. **Implementation:** ruled out. The authors' GeoDE R code computes the same thing as my CD (no gene scaling,
   PCA subspace, γ = 1), and the lab's Python port agrees with mine at r = 0.9994.
2. **Sampling noise (73 vs 367 experiments):** ruled out. Pooled ∫(D(r) − r) dr equals the set-size-weighted mean of
   (AUC − 0.5). Across 2,000 random subsets of 73 experiments, CD beats limma in 0.1% (ChEA) and 0% (ENCODE), and the
   paper's full ordering never appears.
3. **The silver standard rewards expression level:** confirmed. Ranking genes by mean expression alone, with no
   case/control information at all, puts ChEA targets at AUC 0.60 (57 random experiments). That beats every DE
   method (≈ 0.52). Any method that leans toward highly expressed genes gains on this benchmark.
4. **Expression scale:** reproduces the paper. The paper used "processed expression values from the SOFT files".
   Many GEO datasets store MAS5 values on a linear scale. Re-running all 367 experiments on 2^x:

| pooled ∫(D(r) − r) dr, ChEA 2022 | log₂ values (this report) | linear values |
|---|---|---|
| CD (γ = 1) | 0.004 | **0.072** |
| SAM | 0.016 | 0.060 |
| limma | 0.017 | 0.033 |
| Welch t | 0.020 | 0.021 |
| difference of means ("logFC" column) | 0.008 | 0.076 |
| ratio fold change, log₂(mean₂ / mean₁)* | — | 0.010 |

\*computed on a random subset of 71 experiments.

![Fig 3b](figures/real_log_vs_linear.png)

On linear values CD beats limma about 2-fold, SAM beats Welch t, and the conventional ratio fold change sits at
the bottom. That is the paper's ordering, except that SAM edges limma. ENCODE gives the same pattern (CD 0.088
vs limma 0.043). On a linear scale, Σ⁻¹ acting on raw differences favours genes with large absolute changes, which
are the highly expressed genes, and those are enriched for ChIP-seq targets. A plain difference of means does
better than CD: head to head on linear values it has a higher NES in 74% of ChEA experiments (Wilcoxon p = 9 ×
10⁻²²) and 73% of ENCODE (p = 7 × 10⁻¹²). Standardising genes, which removes the expression-scale weighting,
brings CD on linear values back to limma's level or below (median NES 2.17 vs limma 3.09 on ChEA). So on
non-log data CD beats limma, but because of an expression-level effect, not a multivariate one. I can't confirm the
authors analysed linear values (the supplement wasn't retrievable), but this single change reproduces their
whole ordering. Other differences (ChEA 2013 vs 2022, a different experiment set, probe- vs gene-level ranking) may
also contribute.

### CD-ext on real data: no gain yet

For 259 experiments on the 7 platforms with ≥ 150 reference samples, a per-platform compendium was assembled from
all *other* downloaded series on that platform (centred within series, leaving the experiment's own series out),
and CD-ext used its factor-model covariance. CD-ext ties original CD (ChEA median NES 1.58 vs 1.38 for original CD
and 1.84 for limma on the same experiments; Wilcoxon vs original CD p = 0.97). Plausible reasons: 150–1,025
heterogeneous arrays are far fewer than the ≥ 1,000 *homogeneous* samples the synthetic case needed. Also, real
TF responses seem to load on the high-variance co-expression programmes that Σ⁻¹ down-weights (compare the
"DE on first PC" synthetic case). ARCHS4-scale covariance is the obvious next test (done in section 2d).
[tables/real_reference_subset.tsv](tables/real_reference_subset.tsv)

### 2c. RNA-seq: DESeq2 and limma-voom

DESeq2 and limma-voom need raw counts, and the microarray benchmark has none, so I assembled an RNA-seq set.
**Experiments:** KnockTF's curated human TF knockdown/knockout RNA-seq datasets whose TF has a ChEA 2022 set (46).
**Labels:** each comparison's controls and perturbed samples were called from GEO sample annotations, then
reviewed by hand. Where a dataset mixed in other conditions (LPS, oxLDL, androgen, BET degrader, time points, cell
types), only the matched baseline condition was kept (`scripts/curate_rnaseq.py`). That left 40 comparisons with
≥ 2 vs ≥ 2 samples, of which **37 have counts** (35 series, 27 TFs, 2–14 controls and 2–9 perturbed samples).
33 take their counts from ARCHS4, the same pipeline as the ARCHS4 reference in section 2d, and 4 from NCBI GEO's
uniformly processed counts.

DESeq2 (pydeseq2) and limma-voom get raw counts; the other methods get log₂(CPM + 1). All methods share one gene
universe: ≥ 10 reads in total, expressed in ≥ 2 samples, and present in the ARCHS4 reference and correlation
models. A **mean expression only** ranking, which ignores the case/control labels entirely, is the negative
control. **CD-ext** here is the recommended variant from section 2d: limma-voom's moderated t decorrelated by a
context-matched ARCHS4 gene-gene correlation (other variants and controls are compared in 2d).

![Fig 3c](figures/rnaseq_bridge_curves.png)

![Fig 3d](figures/rnaseq_nes.png)

| ChEA 2022, 34 experiments | median NES | median AUC | median AUC **within expression deciles** | vs DESeq2 (win, Wilcoxon p) | vs limma-voom (win, Wilcoxon p) |
|---|---|---|---|---|---|
| Mean expression only (control) | **15.9** | **0.661** | 0.518 | 88%, 3 × 10⁻⁶ | 88%, 2 × 10⁻⁶ |
| **CD-ext** (context-matched ARCHS4 C) | 6.4 | 0.577 | **0.540** | 50%, 0.91 | 65%, 0.31 |
| DESeq2 | 5.5 | 0.570 | 0.516 | — | 76%, 0.0003 |
| Welch t | 5.3 | 0.553 | 0.516 | 29%, 0.006 | 38%, 0.12 |
| SAM | 5.2 | 0.551 | 0.520 | 38%, 0.03 | 35%, 0.14 |
| limma (log CPM) | 5.0 | 0.552 | 0.518 | 29%, 0.003 | 32%, 0.06 |
| limma-voom | 4.9 | 0.558 | 0.515 | 24%, 0.0003 | — |
| CD gene-z | 4.6 | 0.549 | 0.514 | 26%, 0.0004 | 21%, 0.0003 |
| logFC | 4.1 | 0.544 | 0.524 | 41%, 0.04 | 38%, 0.13 |
| CD (γ = 1), original | 3.2 | 0.540 | 0.519 | 26%, 0.0005 | 26%, 0.002 |

ENCODE (20 experiments) gives a similar ordering: DESeq2 8.3 > Welch t 6.8 ≈ limma-voom 6.8 > CD-ext 6.4 >
limma 5.3 > … > CD 2.2, with the mean-expression control at 23.9. Within expression deciles every method sits at
0.491–0.511, CD-ext highest. The perturbed TF itself is ranked near the top by every DE method (median AUC ≥ 0.99;
CD gene-z 0.93). Full table: [tables/rnaseq_summary.tsv](tables/rnaseq_summary.tsv).

The **within-decile AUC** compares ChIP targets only with non-targets of similar expression. Once expression is
controlled this way, the univariate methods are all within ±0.01 of one another and barely above chance. DESeq2's
Wald statistic has the most power for high-count genes, so it leans furthest toward the expression-rich targets,
the same mechanism behind CD's win on linear-scale arrays. So on raw NES DESeq2 leads the univariate methods
(76% of experiments vs limma-voom, p = 0.0003), yet it ties limma-voom within deciles. CD-ext is the only method
that clearly gains within deciles (+0.021 vs limma-voom, p = 0.0003; section 2d). Its raw-NES lead over limma-voom
(6.4 vs 4.9) is not significant.

### 2d. External covariance from ARCHS4

This is recommendation 4 carried out: Σ from tens of thousands of homogeneous RNA-seq samples, tested on RNA-seq
TF perturbations where limma-voom and DESeq2 apply.

**Reference.** 15,158 bulk human RNA-seq samples from ARCHS4 (`human_gene_v2.latest.h5`): 2,000 GEO series drawn
at random from the 27,522 with 6–200 samples and single-cell probability < 0.5, at most 8 samples each. Every
benchmark series is excluded. Values are log₂(CPM + 1) for the 39,958 genes detected in ≥ 20% of samples. The
samples were read in place from the lab's ARCHS4 S3 bucket by a pod on the dev cluster (`benchmark/claude-code/cluster/`).

**Four gene-gene structures,** each a factor model (300 factors, the cap; more eigenvalues than that clear the
Marchenko-Pastur edge, plus a diagonal):

| C from… | what it keeps |
|---|---|
| **study-centred** | genes centred within each series: co-expression *within* studies (top eigenvalue 943; 57% of variance) |
| **pooled** | centred once: between-study and tissue variation kept (top eigenvalue 10,194; 84% of variance) |
| **published** | the ARCHS4 v2.4 gene-gene correlation matrix (29,082 genes, top 300 eigenpairs; 72% of trace) |
| **context-matched** | refitted per experiment on the 150 reference series whose mean profile best matches the experiment's controls (median Spearman ρ 0.64 over 2,000 variable genes) |

**Experiments.** The 40 curated KnockTF experiments, now including the 14 hand-labelled ones without NCBI
counts. 37 are evaluable: 33 with all samples in ARCHS4 (counts from the same pipeline as the reference) and 4
falling back to NCBI counts. 3 have samples in neither.

**First finding: the reference cannot supply the noise scale.** Using Σ_ref directly, as in the simulations,
ranks ChIP targets *below* random (ChEA median NES −0.9; Δ within-decile AUC −0.016 vs limma-voom,
p = 4 × 10⁻⁷). Dividing by ARCHS4 SDs alone, with no gene-gene structure, fails the same way. The cause: in
ARCHS4 the within-study SD of log₂(CPM + 1) is *smallest* for weakly expressed genes (Spearman ρ = +0.47 with
expression), because the pseudocount compresses them. A 3-vs-3 experiment's fold changes for those genes are
mostly counting noise, so dividing by a tiny reference SD promotes pseudogenes and lncRNAs to the top. In the
simulations, reference and experiment shared one noise model, which hid this.

**The fix: Σ = D C D,** with the scale D from the experiment and the correlation C from ARCHS4. The conditional
z then becomes (C⁻¹t)ᵢ / √(C⁻¹)ᵢᵢ, with t the limma-voom moderated t. With C = I this is exactly limma-voom,
so any difference comes from the external gene-gene structure alone.

![Fig 3e](figures/rnaseq_archs4_delta_auc.png)

**Fig. 3e.** Per-experiment change in expression-stratified AUC relative to limma-voom. Blue rows decorrelate the
limma-voom t with an ARCHS4 correlation; gray rows are the gene-shuffled controls, other methods and the
reference-variance ablation.

| ChEA 2022, 34 experiments | median NES | AUC within expression deciles | Δ vs limma-voom: median [95% CI] | wins | Wilcoxon p |
|---|---|---|---|---|---|
| limma-voom | 4.9 | 0.515 | — | — | — |
| **CD-ext, context-matched C** | **6.4** | **0.540** | **+0.021 [+0.007, +0.030]** | 74% | 0.0003 |
| CD-ext, pooled C | 5.1 | 0.525 | +0.010 [+0.004, +0.014] | 68% | 0.006 |
| CD-ext, study-centred C | 4.5 | 0.519 | +0.006 [+0.001, +0.010] | 71% | 0.01 |
| CD-ext, published ARCHS4 correlation | 4.4 | 0.523 | +0.008 [+0.004, +0.009] | 79% | 0.003 |
| control: pooled C, genes shuffled | 4.4 | 0.510 | −0.002 [−0.005, −0.001] | 18% | 7 × 10⁻⁶ |
| control: study-centred C, genes shuffled | 4.7 | 0.512 | −0.002 [−0.004, −0.000] | 26% | 0.01 |
| DESeq2 | 5.5 | 0.516 | +0.000 [−0.001, +0.001] | 53% | 0.79 |
| limma (log CPM) | 5.0 | 0.518 | +0.000 [−0.002, +0.003] | 53% | 0.92 |
| CD, in-sample (original) | 3.2 | 0.519 | −0.000 [−0.005, +0.002] | 50% | 0.64 |
| ablation: ARCHS4 variances, not the experiment's | −0.9 | 0.502 | −0.016 [−0.023, −0.010] | 18% | 4 × 10⁻⁷ |
| Mean expression only (control) | 15.9 | 0.518 | | | |

On ENCODE (20 experiments) the ordering repeats: context-matched +0.010 [+0.004, +0.025] (75%, p = 0.04),
pooled +0.008 (75%, p = 0.007), study-centred +0.003 (80%, p = 0.01). The published correlation is not
significant (p = 0.39), and both shuffled controls are ≈ 0 (p = 0.81, 0.19). The perturbed TF itself is
ranked near the top by every DE method (median AUC ≥ 0.99), with no differences. Full tables:
[tables/rnaseq_archs4_summary.tsv](tables/rnaseq_archs4_summary.tsv),
[tables/rnaseq_archs4_delta_auc.tsv](tables/rnaseq_archs4_delta_auc.tsv).

What this shows:

- **Real co-expression, not decorrelation per se.** Shuffling which gene each row of C belongs to keeps the
  same eigenvalues but makes the score slightly *worse* than limma-voom. Only correctly labelled ARCHS4
  structure helps.
- **Context matters more than removing study effects.** Context-matched > pooled > study-centred. I expected
  study-centring to win because it isolates within-study co-regulation. Instead, the co-expression of the
  experiment's own cell type is what helps, and the pooled C partly carries it through tissue-level structure.
- **Small effects.** +0.006 to +0.021 AUC, against within-decile AUCs of ≈ 0.52 for every method. This is a
  consistent but modest gain over the best univariate statistic, not a step change.
- **Not visible on raw NES.** No CD-ext variant beats limma-voom significantly on unstratified NES (matched:
  median 6.4 vs 4.9, 65% of experiments, p = 0.31), and the study-centred and published versions are slightly
  lower (p = 0.04, 0.006). Raw NES mostly rewards expression level (mean expression alone scores 15.9), and
  decorrelation doesn't add expression bias. DESeq2 remains the top DE method on raw NES (ChEA 5.5, 76% of
  experiments vs limma-voom, p = 0.0003; ENCODE 8.3, 95%, p < 0.001) while tying limma-voom within deciles,
  the same expression-bias pattern as in section 2c.

### 2e. Tuning CD-ext: factor count and matched studies

`scripts/tune_cdext.py` scores every RNA-seq experiment on a grid of 20 configurations:

- **source of C:** the global study-centred model, or a model refitted on the 50, 150 or 400 best-matched
  reference series;
- **k:** 25, 50, 100, 200 or 300 factors, taking the top k of each fit and recomputing the specific variances.

The metric is the expression-stratified AUC. Model selection is **nested leave-one-experiment-out**: for each
held-out experiment, the configuration with the best mean on the *other* experiments is chosen, then scored on the
held-out one. Full tables: [tuning/grid.tsv](tuning/grid.tsv), [tuning/nested_cv.tsv](tuning/nested_cv.tsv).

| mean AUC within expression deciles | k = 25 | 50 | 100 | 200 | 300 |
|---|---|---|---|---|---|
| ChEA: global C | 0.522 | 0.523 | 0.527 | 0.529 | 0.531 |
| ChEA: matched 50 studies | 0.529 | 0.536 | 0.545 | **0.550** | **0.550**¹ |
| ChEA: matched 150 | 0.526 | 0.530 | 0.536 | 0.544 | 0.546 |
| ChEA: matched 400 | 0.520 | 0.526 | 0.529 | 0.533 | 0.536 |
| ENCODE: global C | 0.507 | 0.507 | 0.508 | 0.510 | 0.511 |
| ENCODE: matched 50 | 0.514 | 0.519 | 0.521 | 0.518 | 0.518¹ |
| ENCODE: matched 150 | 0.511 | 0.515 | 0.518 | **0.523** | 0.521 |
| ENCODE: matched 400 | 0.510 | 0.513 | 0.515 | 0.518 | 0.521 |

limma-voom: ChEA 0.524, ENCODE 0.503. ¹ About 375 samples support at most ≈ 185 factors, so k = 300 equals k = 200
there.

| held-out Δ vs limma-voom (mean; wins; Wilcoxon p) | ChEA, 33 experiments | ENCODE, 20 experiments |
|---|---|---|
| **nested-CV tuned** | +0.022; 79%; p = 0.0003 | +0.020; 90%; p = 0.0002 |
| untuned default (matched 150, k = 300) | +0.022; 82%; p = 1 × 10⁻⁵ | +0.018; 80%; p = 0.003 |
| global C, k = 300 | +0.007; 73%; p = 0.01 | +0.008; 80%; p = 0.01 |

- **Tuning buys nothing over the defaults.** Inner CV picks matched 50 / k = 200 for ChEA and matched 150 /
  k = 200 for ENCODE. Neither beats matched 150 / k = 300 on held-out experiments (tuned − default: ChEA +0.000,
  p = 0.67; ENCODE +0.002, p = 0.25). The gain over limma-voom is therefore not an artefact of choosing the
  configuration on the test data.
- **More factors help** in every source, up to the 300 cap, so the cap is not hurting. Fewer factors converge on
  limma-voom.
- **Fewer, closer studies beat more, looser ones.** Matched 50–150 > matched 400 > global. The useful
  co-expression is context-specific, which agrees with the context-matched > pooled > study-centred order in
  section 2d.

### 2f. Mouse replication

The same pipeline on mouse, with nothing tuned on the human results:

- **Reference:** a separate mouse ARCHS4 reference (`mouse_gene_v2.latest.h5`): 15,163 samples from 2,000 series,
  32,454 genes, all mouse KnockTF series excluded. Study-centred model: top eigenvalue 653, 59% of variance.
  Pooled: top eigenvalue 8,537, 88%. There is no published-correlation variant, because the mouse correlation
  file would have to come from the cloud replica.
- **Experiments:** 25 hand-curated KnockTF mouse knockdowns/knockouts (`scripts/curate_rnaseq_mouse.py`), 2–9
  samples per group, all with counts in ARCHS4.
  - Curation fixed several labels: GSE138980 is a β-catenin siRNA, not EZH2; GSE175763's "TBX20" arm was the
    Gata4 knockdown, and both arms are now used; GSE154002's controls mixed knockout and infected samples.
  - Two dCas9-p300 *activation* experiments were dropped.
  - Nine experiments were rescued by hand.
- **Gene symbols:** upper-cased to match ChEA/ENCODE, which are mostly human ChIP-seq.

Results are in `results/rnaseq_archs4_mouse/per_experiment.tsv`.

| mouse, Δ AUC within expression deciles vs limma-voom: median (wins; Wilcoxon p) | ChEA, 23 experiments | ENCODE, 16 experiments |
|---|---|---|
| **CD-ext, context-matched C** | **+0.024 (83%; p = 0.0006)** | +0.005 (69%; p = 0.21) |
| CD-ext, pooled C | +0.027 (83%; p = 0.001) | +0.009 (62%; p = 0.19) |
| CD-ext, study-centred C | +0.015 (83%; p = 0.04) | +0.010 (56%; p = 0.27) |
| control: pooled C, genes shuffled | −0.003 (17%; p = 0.001) | −0.003 (31%; p = 0.08) |
| control: study-centred C, genes shuffled | −0.003 (30%; p = 0.003) | −0.001 (38%; p = 0.18) |
| DESeq2 | +0.000 (57%; p = 0.26) | +0.001 (56%; p = 0.56) |
| CD, in-sample (original) | −0.002 (48%; p = 0.94) | −0.001 (38%; p = 0.46) |
| ablation: ARCHS4 variances (whole Σ) | −0.007 (39%; p = 0.18), NES −1.5 | −0.009 (31%; p = 0.09), NES −4.4 |
| ablation: logFC / ARCHS4 SD | −0.027 (9%; p = 1 × 10⁻⁵), NES −2.2 | −0.030 (6%; p = 4 × 10⁻⁴), NES −6.1 |

- **The ChEA result replicates in a second species.** The effect is the same size as in human (+0.021 for
  matched C, section 2d). Matched and pooled C both help, the shuffled controls are slightly worse than
  limma-voom, and taking the variances from the reference again ranks targets below random on raw NES.
- **ENCODE is positive but not significant.** All three real-C variants are above limma-voom in median, but only
  16 experiments have an ENCODE set.
- **In mouse the gain also shows on raw NES.** Matched C has a median NES of 6.2 vs 3.2 for limma-voom on ChEA
  (78% of experiments, p = 0.004) and 4.8 vs 2.4 on ENCODE (p = 0.02). DESeq2 also beats limma-voom on raw NES
  (ChEA 4.4, p = 0.004), and mean expression alone still scores highest (12.7 / 22.1).

### 2g. CD-update: the refreshed package (`packages/pycd2`)

`packages/` holds the hackathon's rewrite of CD as two packages that should give the same result: **pycd2**
(Python) and **rcd2** (R). The benchmark installs pycd2 from `../../packages/pycd2` and runs it as **CD-update** in
all four benchmarks (`cdbench.methods.cd_update`, at γ = 1).

**pycd2 0.0.3 standardises genes by default (`normalize_genes=True`), so CD-update is now CD gene-z.** Every
CD-update row in this report comes from 0.0.3, and every NES, AUC and stratified AUC is identical to
"CD (γ = 1, gene-z)" on the 367 microarray experiments, the 37 human and 25 mouse RNA-seq experiments and all
synthetic runs. With `normalize_genes=False` it is GeoDE 1.0 again: coefficients match the original CD (γ = 1) to
1 × 10⁻¹⁵, as version 0.0.2 did by default. `tests/test_cdbench.py::test_cd_update_matches_benchmark_cd` checks
both.

What this means:

- **CD-update is level with limma on arrays, not better.** On ChEA it has median NES 1.81 vs limma 1.80
  (Wilcoxon p = 0.35); within 200 expression bins it leads limma by a small margin (section 2h). On RNA-seq it ties
  limma-voom.
- **It differs from the CD currently shipped in `maayanlab-bioinformatics`.** That version z-scores each *sample*
  first, and on 31 experiments its coefficients have cosine similarity as low as 0.79 with GeoDE 1.0's. This
  matches the drift that `packages/README.md` reports. The shipped version was never benchmarked here.
- **The external correlation is not in pycd2 yet.** CD-ext (sections 2d–2f, 2i) is the only variant that gains
  on RNA-seq. It would fit pycd2's interface as a function that takes a reference factor model; the CD-ext code in
  the local `maayanlab-bioinformatics` clone is a ready starting point.

### 2h. Controlling for expression level

Sections 2b and 2c showed that ChIP-seq targets are highly expressed genes, so a method that leans toward high
expression wins the raw benchmark. Every runner now reports two controls:

- **"Mean expression only (negative control)"**: genes ranked by mean log expression across all samples, with no
  case/control labels. Any score it reaches is expression bias.
- **AUC within expression bins**: genes are binned by mean expression, a Mann-Whitney AUC of targets vs
  non-targets is computed inside each bin, and the bins are averaged weighted by their number of targets. Targets
  are then only compared with non-targets of similar expression.

**Deciles were not fine enough.** Within deciles the label-free control still scored above 0.5: 0.517 on ENCODE
arrays, and 0.518 on both KnockTF standards, where it beat limma-voom on ENCODE (+0.022, 70% of experiments,
p = 0.015). Targets are concentrated at the top of each decile. With 50 bins the control fell to 0.504, and with
**200 bins** (about 100–200 genes per bin) to 0.500–0.502 on every standard. Method results moved by less than
0.001. 200 bins is now the primary expression-controlled metric (`metrics.FINE_BINS`, column `AUC_expr_fine`);
the decile column is kept for comparison. The tuning (2e) and synthetic (3c) sections still use deciles: in 3c
the planted genes are spread uniformly over expression, so deciles suffice there.

**Microarray, 367 experiments, median AUC within 200 bins, paired vs limma:**

| method | ChEA (321): AUC | wins vs limma | Wilcoxon p | ENCODE (155): AUC | wins | Wilcoxon p |
|---|---|---|---|---|---|---|
| Mean expression only (control) | 0.500 | 35% | 3 × 10⁻¹⁰ (worse) | 0.502 | 50% | 0.99 |
| **CD gene-z (γ = 1) = CD-update** | **0.510** | 64% | 3 × 10⁻⁸ (better) | **0.504** | 69% | 1 × 10⁻⁶ (better) |
| Welch t | 0.509 | 64% | 3 × 10⁻⁷ (better) | 0.501 | 74% | 3 × 10⁻⁸ (better) |
| limma | 0.508 | — | — | 0.498 | — | — |
| SAM | 0.507 | 43% | 8 × 10⁻⁴ (worse) | 0.498 | 32% | 3 × 10⁻⁸ (worse) |
| CD-ext (platform compendium) | 0.505 | 43% | 0.03 (worse) | 0.498 | 39% | 0.02 (worse) |
| CD (γ = 1), original | 0.502 | 33% | 5 × 10⁻¹¹ (worse) | 0.495 | 23% | 7 × 10⁻¹⁰ (worse) |
| logFC | 0.501 | 28% | 6 × 10⁻¹⁷ (worse) | 0.495 | 21% | 1 × 10⁻¹⁴ (worse) |

The raw-NES ordering holds once expression is controlled: gene-standardised CD and Welch t slightly ahead of
limma, the original CD and logFC behind. The differences are small (≤ 0.008 AUC), and the control's raw NES
(6.5 on ChEA, 11.6 on ENCODE, against limma's 1.8 and 2.2) falls to chance. On **linear** values (2b) CD's raw
lead over limma disappears within bins too: it becomes the worst method (−0.008 vs limma), confirming that the
lead was an expression-level effect.

**RNA-seq (KnockTF, ARCHS4 counts), Δ AUC within 200 bins vs limma-voom, median (wins; Wilcoxon p):**

| | human ChEA (34) | human ENCODE (20) | mouse ChEA (23) | mouse ENCODE (16) |
|---|---|---|---|---|
| Mean expression only (control) | −0.016 (21%; 1 × 10⁻⁴) | +0.001 (50%; 0.47) | −0.008 (43%; 0.05) | +0.000 (50%; 0.82) |
| CD-ext (voom t, matched C) | **+0.021** (79%; 4 × 10⁻⁴) | **+0.011** (75%; 0.03) | **+0.022** (83%; 6 × 10⁻⁴) | +0.004 (62%; 0.21) |
| CD-ext (voom t, pooled C) | +0.011 (68%; 0.01) | +0.009 (75%; 0.006) | +0.028 (83%; 6 × 10⁻⁴) | +0.008 (62%; 0.21) |
| control: pooled C, genes shuffled | −0.003 (21%) | +0.000 (55%; 0.81) | | |

The CD-ext gains of sections 2d and 2f are unchanged at 200 bins, while the gene-shuffled correlation and the
label-free control stay at or below zero. The CD-ext gain is not an expression effect.

### 2i. RummaGEO: CD-ext on 287 more RNA-seq comparisons

Sections 2d–2f rest on 37 human and 25 mouse KnockTF experiments. To test CD-ext on many more, I took every TF
perturbation in the Enrichr library **RummaGEO_GenePerturbations_2025** whose TF has a ChEA 2022 (ChIP-seq) or
ENCODE 2015 target set (`scripts/prepare_rummageo.py`).

- **Samples:** case and control groups come from the RummaGEO 2.5 metadata (`{human,mouse}-gse-processed-meta.json`).
  Counts come from ARCHS4.
- **Size:** 213 human comparisons (54 GSEs, 35 TFs) and 82 mouse (37 GSEs, 31 TFs). 287 have a scorable target set;
  E2A (3), TAF15 (4) and one IRF8 comparison have none left after gene filtering.
- **Perturbation types:** inhibition, knockdown, knockout, overexpression.
- **Independence:** comparisons from the same GSE and TF share samples, so they are averaged into one **GSE × TF
  unit** before paired tests. That leaves 77 units on ChEA (46 human, 31 mouse) and 40 on ENCODE (27, 13).
- **Leak-free reference:** new ARCHS4 references of 2,000 random series (15,136 human and 15,161 mouse samples)
  exclude every series that contains any benchmark sample (86 human and 119 mouse series dropped). The factor
  models are refit (k = 300). The published ARCHS4 correlation (human only) is not leak-free.
- **Methods:** everything from section 2d, DESeq2 included. DESeq2 was run separately (`METHODS=DESeq2`,
  merged with `scripts/merge_shards.py`) on the same counts and gene universe; it scored exactly the same genes as
  limma-voom in all 292 comparisons.
- **Adjusted statistics:** the CD-ext step, z_i = (C⁻¹t)_i / √(C⁻¹)_ii, is applied as a post-hoc normalization to
  three more base statistics: limma's moderated t on log CPM, DESeq2's Wald statistic, and Welch t (converted to z
  through its p-value), each with pooled and matched C (`methods.decorrelate`). The matched C is fitted once per
  comparison and shared with CD-ext (identical match r in all 292). These were run as separate jobs and merged;
  they scored the same genes as limma-voom everywhere.

**Metric: |score| ranking, within 200 expression bins.** RummaGEO assigns the groups automatically, so which one is
the perturbation is not trusted. Each method's signed per-gene score (limma-voom's moderated t, CD-ext's conditional
z, a CD coefficient, …) is therefore ranked by its absolute value. A target scores well when it changes strongly,
up or down, and swapping case and control changes nothing. The AUC is computed within 200 bins of mean expression
(section 2h).

![Fig RG](figures/rummageo_delta_auc.png)

**Fig. RG.** Difference from limma-voom per GSE × TF unit, |score| AUC within 200 expression bins. Each base
method is followed by its ARCHS4-adjusted versions. Blue: statistic adjusted with real ARCHS4 co-expression (C;
limma-voom + C is CD-ext); gray: unadjusted methods, controls and the ablation. Black: median with 95% bootstrap CI.

| Δ AUC vs limma-voom: median (wins; Wilcoxon p) | ChEA, 77 units | ENCODE, 40 units |
|---|---|---|
| **CD-ext, context-matched C** | **+0.018** (87%; 1 × 10⁻¹⁰) | +0.004 (57%; 0.2) |
| CD-ext, pooled C | +0.016 (86%; 3 × 10⁻¹⁰) | +0.010 (72%; 1 × 10⁻⁴) |
| CD-ext, study-centred C | +0.011 (78%; 3 × 10⁻⁸) | +0.013 (85%; 7 × 10⁻⁷) |
| CD-ext, published correlation (human only) | +0.010 (72%; 7 × 10⁻⁵) | −0.002 (44%; 0.9) |
| control: pooled C, genes shuffled | −0.003 (21%) | −0.001 (35%; 0.2) |
| control: study-centred C, genes shuffled | −0.003 (18%) | 0.000 (50%; 0.7) |
| DESeq2 | +0.001 (68%; 3 × 10⁻⁴) | +0.000 (62%; 0.2) |
| DESeq2 + ARCHS4 C, matched | +0.017 (86%; 2 × 10⁻¹⁰) | +0.002 (57%; 0.2) |
| DESeq2 + ARCHS4 C, pooled | +0.015 (86%; 3 × 10⁻¹⁰) | +0.009 (70%; 5 × 10⁻⁴) |
| limma (log CPM) + ARCHS4 C, matched | +0.018 (87%; 5 × 10⁻¹¹) | +0.003 (55%; 0.06) |
| limma (log CPM) + ARCHS4 C, pooled | +0.017 (84%; 3 × 10⁻¹⁰) | +0.009 (82%; 7 × 10⁻⁷) |
| Welch t + ARCHS4 C, matched | +0.017 (87%; 4 × 10⁻¹⁰) | +0.009 (78%; 1 × 10⁻⁴) |
| Welch t + ARCHS4 C, pooled | +0.014 (78%; 2 × 10⁻⁶) | **+0.018** (85%; 2 × 10⁻⁶) |
| CD-update (= CD gene-z) | −0.001 (48%; 0.3) | +0.005 (80%; 6 × 10⁻⁵) |
| Welch t | −0.001 (45%; 0.4) | +0.005 (75%; 2 × 10⁻⁴) |
| limma (log CPM) | +0.001 (53%; 1.0) | +0.002 (57%; 0.09) |
| logFC | −0.002 (44%; 0.8) | −0.005 (25%; 0.02) |
| CD (γ = 1), original | −0.003 (38%; 0.1) | −0.005 (25%; 0.006) |
| ablation: Σ with ARCHS4 variances | −0.010 (30%; 3 × 10⁻⁴) | +0.001 (50%; 0.9) |
| control: mean expression only (no labels) | −0.018 (19%) | +0.001 (52%; 0.9) |

- **ChEA: the KnockTF gain replicates, at the same size.** Matched C gives +0.018 here vs +0.021 on KnockTF human
  and +0.022 on mouse. It holds in both species (human +0.019, 87% of units; mouse +0.017, 87%) and for every
  perturbation type: human inhibition +0.022 (18 units), knockdown +0.015 (10), knockout +0.015 (9); mouse
  knockout +0.015 (16), knockdown +0.013 (5), overexpression +0.017 (5)
  ([tables/rummageo_by_type.tsv](tables/rummageo_by_type.tsv)). Shuffling the genes of C removes it.
- **ENCODE: smaller, and partly shared.** Study-centred and pooled C gain +0.010 to +0.013. Matched C does not
  (+0.004, n.s.), and gene-standardised CD and Welch t gain +0.005 too. ENCODE has fewer units (40) and fewer
  TFs, and its sets are cell-line specific.
- **Every non-CD-ext method stays within ±0.005 of limma-voom.** The original CD and logFC are slightly behind.
- **Against DESeq2 the picture is the same.** DESeq2 is level with limma-voom within bins (+0.001), so CD-ext with
  matched C beats it by +0.016 on ChEA (82% of units, p = 7 × 10⁻¹⁰; pooled C +0.014, study-centred +0.011) and
  by +0.007 to +0.012 on ENCODE with pooled or study-centred C (p ≤ 0.002). Without expression control DESeq2
  leads limma-voom (raw AUC +0.008, 91% of units, p = 2 × 10⁻¹¹) and ties CD-ext, as on KnockTF (section 2c):
  its raw lead is an expression-level effect.
- **The adjustment helps every base statistic, by about the same amount.** Gain of each adjusted method over its
  own unadjusted base (ChEA, 77 units; matched C / pooled C):

  | Base statistic | + matched C | + pooled C |
  |---|---|---|
  | limma-voom (= CD-ext) | +0.018 (87%; 1 × 10⁻¹⁰) | +0.016 (86%; 3 × 10⁻¹⁰) |
  | limma (log CPM) | +0.017 (82%; 2 × 10⁻¹⁰) | +0.016 (83%; 3 × 10⁻¹⁰) |
  | DESeq2 Wald | +0.017 (82%; 3 × 10⁻⁹) | +0.014 (83%; 4 × 10⁻⁹) |
  | Welch t → z | +0.018 (83%; 7 × 10⁻¹⁰) | +0.011 (75%; 5 × 10⁻⁷) |

  It holds in each species: matched C gives +0.016 to +0.019 per base in human (46 units) and +0.014 to +0.017 in
  mouse (31). On ENCODE, pooled C adds +0.007 to +0.009 to every base (p = 10⁻⁴ to 0.01) and matched C adds
  nothing significant, as for CD-ext. Welch t + pooled C is the best ENCODE row (+0.018) because Welch t already
  starts +0.005 above limma-voom there. After adjustment the four bases are within 0.002 of each other on ChEA. So the gain
  comes from the co-expression adjustment, not from limma-voom or from CD, and the adjustment can be offered as a
  normalization for any per-gene DE statistic that is roughly N(0, 1) under the null. It also inherits CD-ext's
  signature: on the shared-direction metric (ChEA) every adjusted statistic falls to −0.013 to −0.016 vs
  limma-voom ([figures/rummageo_delta_auc_shared.png](figures/rummageo_delta_auc_shared.png)).
- **Without expression control the benchmark is mostly expression.** Raw AUCs (no bins): the label-free
  mean-expression ranking scores 0.65 on ChEA and 0.70 on ENCODE, above every method (0.55–0.58). It is at
  0.500 within 200 bins.

**A second question: do the targets move in one shared direction?** A different metric ranks genes by signed
score and rewards targets sitting together at either end (`metrics.enrichment_two_tailed`; like |score|, it is
unaffected by swapping case and control). On it, CD-ext is *below* limma-voom on both standards (ChEA −0.014,
21% of units; ENCODE −0.014, 10%), and the same holds on KnockTF (−0.012 to −0.028). Univariate methods keep a
TF's targets moving together, in large part because the targets are co-expressed. CD-ext removes the part of each
gene's change that its co-expression partners predict, which lifts targets to the extremes of |score| but splits
them between the up and down ends. This fits section 3c: CD-ext helps where targets move against their
co-expression partners. Since the direction of these signatures is unknown, the |score| ranking is the primary
metric ([figures/rummageo_delta_auc_shared.png](figures/rummageo_delta_auc_shared.png) shows the other).

## 3. Synthetic data

### 3a. Clark 2014 generator: reproduces, with a caveat

![Fig 4](figures/synthetic_clark_roc_random.png)

**Fig. 4.** The paper's generator, with the DE vector m̂ placed on a randomly chosen PC. CD (γ = 1) dominates the
univariate methods, as in the paper's Fig. 7 (D = 20, N = 10: AUC 0.94 vs 0.68 for limma).

| DE vector on… | limma | logFC | CD (γ = 1) | CD gene-z | CD-ext |
|---|---|---|---|---|---|
| first PC (literal reading) | 0.47–0.72 | **0.72–0.83** | 0.51–0.54 | 0.34–0.55 | 0.50 |
| random PC | 0.57–0.69 | 0.59–0.71 | **0.71–0.94** | 0.68–0.94 | 0.68–0.88 |
| last PC | 0.59–0.69 | 0.58–0.68 | **0.75–0.98** | 0.71–0.97 | 0.95–0.99 |

(Range over D ∈ {10, 20} × N ∈ {3, 10}; ROC curves for each placement in `figures/synthetic_clark_roc_*.png`.)

The text says m̂ "provides the seed" of the basis and that PC *i* has variance e^−(i−1), which literally puts the
signal on the highest-variance axis. That is exactly where Σ⁻¹ down-weights, and CD is at chance. CD's advantage
in this generator comes entirely from signal lying in *low-variance* directions of a low-rank covariance, which
an unbiased random placement usually produces. Whether real perturbation signatures look like that is the
real question, and the real-data results above suggest mostly not.

### 3b. Univariate-only vs. correlated genes (item 3)

![Fig 5](figures/synthetic_categories_gaussian.png)

**Fig. 5.** Recovery of planted DE genes (ROC AUC, mean ± SD over 10 replicates). p = 5,000 genes, heteroscedastic.
*Univariate only*: independent genes, 500 with independent mean shifts. *Correlated modules*: half the genes in
latent-factor modules (within-module ρ ∈ [0.7, 0.95]), plus two kinds of DE genes:
- **independent DE**: 200 ordinary mean shifts outside modules.
- **module-contrast DE**: in selected modules, half the genes shift +δ and half −δ, so the module mean doesn't
  move. Each gene's shift is small relative to its marginal SD (δ = 0.5) but large relative to the residual SD once
  the shared factor is removed. This is the correlated-gene signal only a multivariate method can see.

| N = 10, AUC | limma | Welch t | CD (γ = 1) | CD gene-z | **CD-ext** (n_ref = 1,000) |
|---|---|---|---|---|---|
| Univariate only | 0.88 | 0.88 | 0.83 | 0.88 | 0.88 |
| Modules (many small), independent DE | 0.88 | 0.88 | 0.83 | 0.88 | 0.87 |
| Modules (many small), **module-contrast DE** | 0.66 | 0.66 | 0.63 | 0.66 | **0.90** |
| Modules (few large), **module-contrast DE** | 0.63 | 0.63 | 0.68 | 0.68 | **0.92** |

- **Univariate data:** all methods tie (item 3's hypothesis holds). Original CD ties logFC instead, because it
  doesn't standardise.
- **Correlated data:** in-sample CD gives almost no multivariate benefit. Its covariance lives in the ≤ 2N − 1
  dimensional sample span, so it cannot represent 125 (or even 10) modules from 6–20 samples. Only with few large
  modules and N = 10 does it edge ahead (0.68 vs 0.63).
- **CD-ext** takes Σ from 1,000 reference samples using a POET-style factor model: top PCs above the
  Marchenko-Pastur edge plus a diagonal. It reports a **conditional z** per gene, (Σ⁻¹δ)ᵢ / √(Σ⁻¹)ᵢᵢ, i.e. each
  gene's shift after regressing out all the others. That recovers the module-contrast genes (0.90–0.92) and keeps
  parity on ordinary DE. In exploratory runs, Ledoit-Wolf shrinkage instead of the factor model, or only 200
  reference samples, lost most of that gain.

**Counts.** With negative-binomial counts (Gaussian copula) on the same designs
(`figures/synthetic_categories_counts.png`), limma-voom ≈ limma on log-CPM ≈ the CD variants. DESeq2 is about
0.01–0.02 AUC lower in these small-N designs. The count transform swamps the module-contrast signal for every
method (AUC ≈ 0.6), and CD-ext was not run on counts.

![Fig 6](figures/synthetic_nes_modules.png)

**Fig. 6.** The same NES statistic as on real data, computed on the planted sets. CD-ext separates from the pack
only on the module-contrast set.

### 3c. Synthetic counts on real ARCHS4 co-expression

The generators in 3a–3b invent their correlation structure, and their reference shares the experiment's noise
model, which hid the noise-scale failure found on real data (section 2d). This simulation takes both from ARCHS4
(`scripts/run_synthetic_archs4.py`).

**Design.** The 2,000 ARCHS4 reference series are split at random into two halves (about 5,000 samples each), and a
study-centred factor model (300 factors) is fitted to each on the same 5,000 randomly chosen expressed genes.
Half A's correlation is the **truth** C_A. Half B's is the C that **CD-ext uses**, so the method never sees the
studies that generated the data. Off-diagonal entries of the two halves correlate at r = 0.89. Each simulated
experiment draws:

- the baseline profile of a random half-A series;
- per-gene biological CVs, larger for weakly expressed genes;
- log-normal biological variation with correlation C;
- Poisson counts at library sizes drawn from real ARCHS4 samples.

N = 3, 5, 10 per group, 8 replicates each, so 24 simulated experiments per scenario. The three scenarios:

| scenario | truth C | planted signal |
|---|---|---|
| no co-expression | I | 300 genes shifted independently (±0.5–1.5 biological SD) |
| **co-expression contrast** | C_A | the same independent shifts: a planted gene moves, its co-expression partners don't |
| propagated network | C_A | Δ = C_A w, w sparse on 100 direct targets of 1 conditional SD each (the literal CD premise b = Σ⁻¹Δ) |

![Fig 7](figures/synthetic_archs4_delta_auc.png)

**Fig. 7.** Per simulated experiment, the change in expression-stratified AUC of the planted genes vs limma-voom.
Full table: [tables/synthetic_archs4_delta_auc.tsv](tables/synthetic_archs4_delta_auc.tsv).

| Δ within-decile AUC vs limma-voom, median [95% CI] (wins) | no co-expression | co-expression contrast | propagated network |
|---|---|---|---|
| CD-ext, oracle C | (= limma-voom) | **+0.071 [+0.058, +0.086]** (100%) | −0.030 [−0.042, −0.018] |
| **CD-ext, C from other ARCHS4 studies** | −0.012 [−0.018, −0.008] (0%) | **+0.018 [+0.008, +0.025]** (83%) | +0.009 [−0.003, +0.029] |
| control: C with genes shuffled | −0.016 | −0.020 [−0.025, −0.016] | −0.006 |
| DESeq2 | +0.002 | +0.006 | +0.002 |
| limma (log CPM) | −0.006 | +0.000 | −0.000 |
| CD, in-sample (original) | −0.012 | −0.004 | +0.000 |
| whole ARCHS4 Σ, reference variances (old CD-ext) | −0.031 [−0.039, −0.021] | +0.000 [−0.016, +0.011] | −0.008 |
| logFC / ARCHS4 SD | −0.020 | −0.014 | +0.001 |

- **Univariate truth: ties, at a small price.** Without co-expression, all univariate methods tie
  (stratified AUC 0.62 / 0.70 / 0.79 at N = 3 / 5 / 10). Decorrelating with a C that isn't there costs CD-ext
  about 0.012 AUC, the same as a gene-shuffled C. This is the cost of the method when its assumption is wrong.
- **Co-expression contrast: CD-ext wins, and the size matches the real data.** With C estimated on *other*
  studies, CD-ext beats limma-voom at every N: +0.013 (N = 3), +0.018 (N = 5), +0.023 (N = 10), winning 75–88% of
  experiments. The real RNA-seq gain was +0.006 to +0.021 (section 2d). The oracle C reaches +0.07, so a better
  reference has room to give up to three times more. The shuffled control loses 0.02. In-sample CD gains nothing
  (−0.004), as in 3b.
- **The noise-scale failure reproduces.** Fig. 8 shows each method's top 200 genes. Ranks that take variances
  from ARCHS4 promote weakly expressed genes: 49% (whole Σ) and 60% (logFC / ARCHS4 SD) of the top 200 come from
  the lowest-expressed 30% of genes, against 20% for limma-voom and 10% for CD-ext. With no co-expression, the
  whole-Σ version is the worst method (−0.031). Planted genes here are spread uniformly over expression, so this
  failure costs less AUC than on ChIP-seq targets, which are mostly well expressed (NES −0.9 in 2d).
- **Propagated network: a stress test that nothing passes.** When the shift is spread through C_A
  (Δ = C_A w), ARCHS4's dominant factors (top eigenvalue ≈ 200 on the correlation scale) move about 80% of
  non-target genes by more than 1 biological SD. Every method is near chance within deciles (≈ 0.57–0.60), and
  the oracle C is *worse* than limma-voom. The t statistics' noise follows the total (biological + Poisson)
  correlation, not C_A. Under shifts this large, the small mismatch is amplified by C⁻¹, and using the exact total
  correlation (`oracle total C` in the tables) doesn't rescue it. A typical single-TF knockdown doesn't move most of the
  transcriptome, so this scenario bounds where conditional scores can be trusted rather than predicting their real-data behaviour.

![Fig 8](figures/synthetic_archs4_low_expression.png)

**Fig. 8.** Share of the lowest-expressed 30% of genes among each method's top 200 (co-expression contrast
scenario). The dashed line is the share expected by chance.

### 3d. At what sample size does in-sample covariance help?

Sections 3b and 3c stop at 10 samples per group. `scripts/run_n_sweep.py` extends the correlated-module simulation
of 3b (5,000 genes, Gaussian, 6 replicates per point) to N = 3 … 1,000 per group. Effect sizes shrink as 1/√N
(module contrast 1.5/√N SD, independent 3/√N SD), which keeps limma's AUC roughly constant (0.61–0.69 for module
contrast, 0.84–0.89 for independent DE). The only question left is what the covariance estimate adds.

![Fig 9](figures/n_sweep_delta_auc.png)

**Fig. 9.** Change in AUC vs limma for module-contrast genes (top) and independent DE genes (bottom). Two module
structures (columns).

- **N ≤ 10: never.** Every in-sample CD variant is within ±0.04 of limma, usually below it. This matches 3b,
  3c and all the real data (2–14 samples per group).
- **N ≈ 20–250: yes, for module-contrast genes, and mostly with gene standardisation.**
  - With a few large modules, gene-standardised CD gains +0.10 to +0.13 AUC from N = 20 to 250, and plain CD
    (GeoDE 1.0, i.e. CD-update with `normalize_genes=False`) +0.03 to +0.08.
  - With many small modules the gain is smaller and later: gene-standardised +0.02 to +0.04 at N = 50–250, plain
    CD ≈ 0.
  - Plain CD also costs 0.02–0.07 on independent DE at every N; gene-standardised CD doesn't.
  - Even at its best, in-sample CD recovers at most a third of the oracle's lead (+0.35). An external Σ (CD-ext,
    1,000 reference samples) recovers about 70% of it at *every* N, from N = 3 up.
- **N ≥ 500: CD collapses, because of GeoDE's PC rule, not the method.** GeoDE keeps only PCs with more than 0.1%
  of the variance. With 2N samples the variance spreads over 2N − 1 PCs: at N = 1,000 only 113 of 1,999 pass,
  covering 56% of the variance, and the rest of the signal is thrown away.
  - Lowering the cutoff to 10⁻⁴ restores it. At N = 500 (one replicate, few large modules) plain CD goes from
    AUC 0.55 to 0.75, vs limma 0.62.
  - At N = 1,000, even with all PCs kept, CD only matches limma (0.69 vs 0.70). With p / n = 2.5, the sample
    covariance is still noisy.

So with typical sample sizes, an in-sample covariance does not help. It starts to pay off from a few dozen samples
per group, and then only for structured signal, only with gene standardisation, and only if the PC cut-off scales
with N. These are idealised Gaussian modules. Real co-expression (3c) is weaker and less block-like, so the
real-data threshold is likely higher.

## 4. Recommendations for a refreshed CD

1. **Analyse log-scale data and standardise genes.** Expose gene standardisation in `maayanlab-bioinformatics`
   (`zscore(..., axis=1)`) and fix the misleading comment. That takes CD from clearly worse than limma to parity
   on log data. Feeding linear-scale values inflates CD's apparent performance through an expression-level bias.
2. **Drop the claim that CD outperforms limma** on TF ChIP-seq benchmarks. With 367 experiments and two silver
   standards it doesn't on log data. The 2014 advantage reproduces only on linear values, where a plain
   difference of means matches it, and the 2014 synthetic advantage depends on where the signal sits in the
   covariance.
3. **Control for expression level in silver-standard benchmarks.** Include a "mean expression only" baseline and
   report AUCs within fine expression bins (200 here; deciles leave the control above 0.5, section 2h). On both
   arrays and RNA-seq the raw ChIP-seq benchmark mostly measures expression bias: the label-free control beats
   every method raw, and within bins every method is within 0.03 of 0.5.
4. **The multivariate idea is sound: take the correlation from outside the experiment and the noise scale
   from inside it.** With N ≤ 10, no in-sample estimate can see gene-gene structure, and an external Σ taken
   wholesale imposes the reference's noise scale on the experiment, which fails on real RNA-seq. The version that
   works is **limma-voom t decorrelated by an ARCHS4 correlation C**, which reduces to limma-voom when C = I:
   `FactorCov.fit(reference).correlation().restrict(genes).cd(t)` in `cdbench`. It is now packaged in the local
   `maayanlab-bioinformatics` clone as `maayanlab_bioinformatics.dge.characteristic_direction_external(controls,
   cases, FactorCovariance)`, with tests; nothing is committed upstream. Because the step works the same on
   limma, DESeq2 and Welch t (section 2i), it is also proposed for pycd2 as a stand-alone normalization,
   `pycd2.decorrelate(stat, CoexpressionModel.fit(reference))` (PR #8). Use a **context-matched C** from 50–150
   reference studies resembling the experiment's controls, with as many factors as the reference supports
   (300 here). Nested CV found nothing better (section 2e). The ARCHS4-based simulation (section 3c) shows
   what to expect:
   - a gain where targets move against their co-expression partners;
   - a small cost (≈ 0.01 AUC) where there is no co-expression;
   - instability when a perturbation shifts most of the transcriptome.

   On 287 RummaGEO comparisons (section 2i) the ChEA gain replicates (+0.018 AUC within expression bins, 87% of
   GSE × TF units). Remaining next step: benchmark against a standard that doesn't reward expression level,
   e.g. consistency across replicate perturbations of the same TF.
5. **Report distributions, not just pooled curves.** Per-experiment NES with paired tests shows how small and
   noisy the between-method differences are relative to between-experiment spread.

## Caveats

- ChIP-seq targets are a weak silver standard: median AUC ≈ 0.52 for every method. Mouse array symbols were
  upper-cased to match the human-symbol ChEA/ENCODE sets, which is an approximate orthology mapping.
- ChEA sets are unions over all ChIP-seq studies for a TF, so some are large and diffuse.
- The paper's Table S1 (its 73 GSEs) is in a supplementary PDF that wasn't retrieved, so the experiment set differs,
  and whether the authors analysed linear or log values can't be confirmed.
- SAM uses s₀ = median(s) rather than samr's full s₀ search.
- The RNA-seq set is small (37 human and 25 mouse experiments, 2–14 replicates per group) and KnockTF's own selection;
  three curated comparisons (ESR1 GSE108693, STAT5B GSE175508, ASXL1 GSE163034) have samples in neither ARCHS4
  nor NCBI's count tables and are not evaluated.
- The paper's synthetic generator is ambiguous about which PC carries the DE vector, so all three readings are
  reported.
- ARCHS4 section: 37 experiments, several from the same series (e.g. two ZFX comparisons in GSE102616), so
  experiments are not fully independent. Context matching uses only the controls' expression, never the
  case/control labels or the gold standard. My reference excludes every benchmark series, but the published ARCHS4
  correlation was computed by ARCHS4, presumably from all samples, so it likely includes the benchmark samples.
  Sections 2c and 2d use the same run; the earlier 25-experiment NCBI-counts run is reproducible with
  `COUNTS=ncbi ARCHS=0` (see README) but no longer reported.
- Mouse experiments are scored against mostly human ChIP-seq sets via upper-cased symbols. GSE175763's GATA4 and
  TBX20 comparisons share controls, and five of the 25 experiments are EZH2. Eight curated comparisons keep one
  of several conditions (time point, treatment, medium), so curation choices could move individual results.
- The ARCHS4 simulation (3c) uses a log-normal/Poisson model with an assumed biological-CV distribution. Its
  absolute AUCs depend on the effect sizes chosen. The comparisons between methods within a scenario are the
  result, not the absolute values.
- RummaGEO (2i): the case/control groups come from RummaGEO's automated metadata and were not reviewed by hand,
  which is why the metric ignores direction. Units are GSE × TF averages; several GSEs contribute more than one TF.
  Every CD-ext variant uses the leak-free reference except the published ARCHS4
  correlation, which was probably computed from samples that include the benchmark.
- Tuning (2e) selects among 20 configurations on 33 / 20 experiments; the nested CV guards against
  optimism, but the grid was designed after seeing section 2d.
