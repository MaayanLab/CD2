# CD2 and PAEA2: an integrated resource for geometric differential expression and gene-set analysis

Ma’ayan Lab · Mount Sinai Center for Bioinformatics · Icahn School of Medicine at Mount Sinai

Resource manuscript draft · 11 December 2026 · Author list pending research-team confirmation

## Abstract

Differential expression analysis connects transcriptomic measurements to biological hypotheses, but software interfaces often separate gene ranking, pathway analysis, instruction, and performance evidence. CD2 and PAEA2 integrate Characteristic Direction and Principal Angle Enrichment Analysis in a public web workspace with REST and Model Context Protocol interfaces. The resource accepts normalized expression matrices or independently generated weighted gene signatures, provides six built-in gene-set libraries, and returns signed gene rankings and enrichment results with downloads. An interactive geometric explorer and a ten-step Python notebook tutorial explain covariance shrinkage and an end-to-end workflow. Source snapshots of pycd2, rcd2, and pypaea support local analysis. We describe the implementation differences that prevent these packages from being treated as numerically interchangeable with the deployed JavaScript engine. We also synthesize two repository benchmark studies rather than report newly executed benchmarking. Their results show that normalization, sample size, covariance structure, and silver-standard construction materially affect comparative performance. Gene standardization closes a microarray performance gap, while an experimental external-correlation adjustment improves selected RNA-seq target-recovery metrics. These findings do not establish universal superiority or calibrated gene-level significance for CD. The resource makes the methods accessible while exposing their assumptions, provenance, and limits.

## Introduction

Transcriptomic comparisons are commonly summarized as gene-level differential-expression statistics and then interpreted with prior knowledge of pathways and regulatory programs. Characteristic Direction (CD) instead models the comparison as a direction in joint gene-expression space. Its components rank genes according to their contributions to that direction [1]. Principal Angle Enrichment Analysis (PAEA) extends this geometry by comparing the direction with the subspace associated with a gene set [2]. These representations connect gene ranking and gene-set interpretation without requiring a top-gene cutoff.

The broader differential-expression landscape includes classical tests, empirical-Bayes linear models, count-based generalized linear models, and models of nonlinear expression trajectories or latent cellular states. limma and limma-voom use gene-wise linear models with moderated uncertainty estimates [3,4]. DESeq2 and edgeR model counts using negative-binomial distributions and share information across genes to stabilize estimation [5,6]. SAM uses a stabilized gene-wise score [7], whereas MAST combines gene-wise logistic and continuous-expression models for single-cell data [8]. tradeSeq models nonlinear expression trajectories with splines [9]. Deep generative models such as scVI and associated latent-variable differential-expression procedures learn shared representations across genes [10,11]. These methods answer related but not identical questions.

Two distinctions clarify CD’s position (Table 1). Univariate versus multivariate refers here to whether the expression model or ranking explicitly uses joint information across genes, not to the number of experimental covariates in a design matrix. Linear versus nonlinear refers to the model’s predictor or discriminant geometry on its working scale. A negative-binomial model with a log link remains a generalized linear model; a nonlinear inverse link alone does not place it in the same category as a neural network. Borrowing information for dispersion estimation likewise does not make a gene-wise GLM an explicit gene-covariance model. Rank-based tests such as Wilcoxon are univariate and nonparametric, and do not fit neatly into a linear/nonlinear regression dichotomy.

CD2 and PAEA2 provide a common interface to the historical methods and their newer local implementations. This resource paper describes the web application, educational materials, programmatic access, and package installation, and places reported benchmark findings alongside the relevant limitations. CD2 and PAEA2 are resource names; the present work does not claim a new universally superior statistical estimator.

## Methods

Resource architecture and provenance. The application is a Next.js interface served by a Node.js application in a Docker container on the Ma’ayan Lab Kubernetes infrastructure. Expression and signature requests are processed in application memory; the application does not persist uploaded datasets. This statement concerns application behavior rather than a guarantee about infrastructure logs. The website, REST endpoints, and stateless MCP interface expose the same JavaScript analysis functions. Source code is maintained in MaayanLab/CD2. Tutorial, package, and benchmark content was integrated from MaayanLab/maayanlab-hackathon-2026-cd2 at revision cb40c0ed76dafe0abdf1a68b2254c76cf44d3124 [12,13]. Downloadable provenance records include source revision and asset checksums.

Expression input and CD computation. The web workflow accepts CSV or TSV matrices with genes in rows and samples in columns. Users assign control, perturbation, or excluded status to samples; each included group needs at least two samples. Limits are 25,000 genes, 48 samples, 300,000 matrix values, and a 16 MB request. Input should already be appropriately normalized and transformed. The web engine standardizes each sample across genes, following the older Python GeoDE implementation, before PCA. Components with variance fraction greater than 0.001 are retained. In the retained basis V, with covariance D, average diagonal variance s, group-mean difference d, and covariance weight g, the unnormalized direction is V[gD + (1-g)sI]^-1 V^T d. The result is rescaled to unit Euclidean norm. The default g is 1; lower values increase isotropic shrinkage.

CD interpretation and output. Genes are ranked by absolute coefficient. Positive and negative coefficients are displayed in separate tables and bar charts with a common absolute-coefficient scale; complete and direction-specific TSV downloads are provided. Coefficient signs orient contributions toward the perturbation or control direction but need not equal the sign of the marginal mean difference. The interface therefore reports mean differences separately. The web resource does not provide calibrated gene-level CD p-values or a validated significance threshold. Top-ranked genes are candidates for interpretation, not automatically statistically significant DEGs.

Standalone and downstream enrichment. PAEA2 accepts a complete signed weighted signature, either from CD2 or uploaded/pasted independently. The standalone parser supports optional headers, finite numeric weights, and unique case-insensitive gene identifiers. A gene list without weights is insufficient. For a unit vector b and a set S of overlapping genes, the squared cosine to the set subspace is the sum of b_i squared over i in S. The angle is insensitive to coefficient signs, so a set may be enriched through positive, negative, or mixed contributions. The web implementation evaluates the historical approximate null density with a 10,000-point numerical sum and applies Benjamini-Hochberg correction across supplied sets [2,14]. Sets with fewer than two overlapping genes or covering the entire signature are not tested. Bars show minus log10 of the unadjusted p-value, ordered consistently with the table. Values below 10^-300 are capped only for plotting; original values remain in the results.

Libraries and examples. Built-in libraries are MGI Mammalian Phenotype Level 4 2024 (5,003 sets), WikiPathways Human 2024 (829), KEGG 2026 (352), GWAS Catalog 2025 (2,369), GO Biological Process 2026 (5,954), and ChEA 2022 (757). They are static supplied snapshots, not live synchronized collections. Custom GMT upload supports up to 500 sets; built-in processing allows up to 10,000. Identifiers are matched without species or ortholog conversion. The web example is a user-supplied BioJupies matrix associated with GSE88741: 35,238 genes and six samples labeled as three melanocyte controls and three melanoma samples. Counts were normalized to CPM, filtered at CPM at least 1 in at least two samples, and transformed as log2(CPM+1), retaining 13,782 genes. Headers do not identify the melanoma cell line; the example is not presented as a reproduction of the publication.

Local packages. Source snapshots provide pycd2 0.0.4, rcd2 0.0.4, and pypaea 0.0.1. pycd2 and rcd2 standardize each gene across samples by default, unlike the current web engine. Disabling normalize_genes returns the unstandardized GeoDE R-style calculation; package documentation reports numerical parity under that setting. The package APIs support multiple gamma values, optional within-class covariance, and table or AnnData helpers. pypaea computes exact beta-distribution tail probabilities: for n signature genes and m set genes, squared cosine under a uniformly random direction follows Beta(m/2, (n-m)/2). Thus its probabilities should not be assumed identical to the approximate web PAEA2 values. Package snapshots retain upstream metadata; publication and licensing work is listed as unfinished in the source repository.

Education and reproducibility. The native gamma explorer uses synthetic three-gene data, independent controls in its compact and full views, and drag or keyboard rotation. It illustrates an R-style calculation and does not change the submitted analysis settings. The notebook tutorial comprises ten navigable pages with narrative, code-copy controls, saved tables and figures, and downloadable source and data. It uses GSE139377, with 106 endothelial-cell samples from 53 donors measured under untreated and IL-1beta conditions. Saved outputs use pycd2 0.0.3 and pypaea 0.0.1. Donor pairs are visualized but not modeled as paired effects by its two-group CD comparison. Its sample count exceeds the web endpoint limit, so execution belongs in the local Python workflow. ARCHS4 and Enrichr support data discovery and gene-set retrieval in the tutorial [15,16]. The notebook was integrated with saved outputs rather than re-executed for this resource update.

Programmatic interfaces and verification. POST /api/cd2 takes genes, matrix, groups and optional gamma. POST /api/paea2 accepts signature with libraryId or geneSets; GET /api/libraries enumerates built-in libraries. POST /mcp exposes cd2 and paea2 through JSON-RPC discovery and tool calls. Public llm.txt and llms.txt summarize paths, schemas, limits, and interpretation. Software checks cover numerical behavior, input rejection, directional ranking, standalone signature parsing, independent tutorial controls, and endpoint workflows. These checks establish implementation behavior, not biological validity or clinical suitability.

Benchmark evidence synthesis. Two separately agent-produced studies were inspected in the source repository [13]. One uses 367 CREEDS microarray experiments plus human and mouse KnockTF RNA-seq and a RummaGEO follow-up. The other reconstructs the original study’s experiment list and evaluates 21 ChEA plus 5 ENCODE contrast/library pairs, with several synthetic panels. Metrics include AUROC, bridge curves of early target recovery, and normalized enrichment score (NES). The first report defines NES from an unweighted running-sum statistic normalized against 1,000 random sets of matching size. ChIP-seq targets are a silver standard rather than experimentally established DE labels. Follow-up analyses use target-recovery AUC within 200 bins of mean expression to reduce expression-level confounding. We report the studies’ values and tests with their denominators; no benchmarking or meta-analysis was newly executed.

## Results

An integrated analysis resource. The deployed workspace supports both matrix-to-signature-to-enrichment analysis and enrichment directly from an external weighted signature. Built-in libraries eliminate the need to construct a GMT file for common annotations, while custom upload preserves flexibility. Results retain full signatures for enrichment even when positive and negative genes are shown separately. The tutorial, package installation instructions, benchmark figures with legends, provenance record, and downloadable manuscript are connected through the same site. These are concrete interface and documentation outcomes, rather than evidence of increased statistical accuracy.

Microarray comparisons depend on preprocessing. In the Claude Code report, the 321 evaluable ChEA comparisons had median NES 1.50 for original CD, 1.80 for limma, and 1.81 for gene-standardized CD (Figure 1). Original CD was worse than limma in the paired comparison (reported Wilcoxon p = 10^-9); gene-standardized CD was not distinguishable from limma by that test (p = 0.35). The collection contained 367 experiments overall, and only 155 evaluable ENCODE comparisons, so 367 should not be used as the denominator for every statistic. The report’s linear-scale diagnostic restored an apparent CD advantage, but a label-free mean-expression ranking performed even better. This motivates expression-matched controls rather than interpreting the raw ordering as proof of improved perturbation detection.

Synthetic advantages are conditional. In the Codex matched-count design, six samples per group and ARCHS4-correlated counts gave mean AUROC about 0.965 for CD/CD-update and 0.948 for PyDESeq2 for randomly located changes. With matched independent counts, PyDESeq2 reached 0.952 versus about 0.936 for CD (Figure 2). These are descriptive means over ten seeds with twofold effects and negative-binomial dispersion 0.15, not significance claims. A separate well-sampled correlated-pair setting favored Ridge CD, whereas the advantage disappeared in a higher-dimensional, small-sample setting. The studies’ correlated simulations differ in gene count, covariance construction, and metric and do not support a single universal conclusion. Moreover, CD-update in the Codex report predates the gene-standardization default and cannot be equated to the later package without a rerun.

External correlations yield promising but distinct results. The RummaGEO follow-up scored 287 comparisons from 89 GEO series, aggregating comparisons into GEO-series by TF units. Context-matched CD-ext improved expression-stratified AUC over limma-voom by a median 0.018 in 77 ChEA units, with 87% wins and reported paired Wilcoxon p = 10^-10 (Figure 3). The corresponding 40-unit ENCODE result was only 0.004, with 57% wins and p = 0.2. Gene-shuffled correlation controls removed the ChEA gain. Similar adjustments applied to other base statistics also improved selected metrics, suggesting an external co-expression adjustment rather than an advantage unique to CD. CD-ext is not provided by the current web endpoint; these reported findings motivate future work rather than describe deployed functionality.

Documentation exposes implementation differences. The new package instructions identify the default gene-wise standardization, exact pypaea probabilities, and versioned source downloads. The notebook’s saved-output versions and its larger sample count are shown explicitly. Consequently, a user can follow the local workflow without assuming that the website will reproduce every displayed notebook result. The resource also separates gene-level ranking from gene-set significance and documents that PAEA enrichment does not imply coordinated up-regulation.

## Discussion

The principal contribution of CD2 and PAEA2 is integration with explicit methodological context. A shared web workspace, external-signature input, package downloads, machine-readable documentation, and an embedded educational workflow reduce friction between mathematical intuition and practical analysis. The geometric representation is particularly useful for explaining why joint covariance can alter a gene’s importance relative to its marginal mean shift. It does not remove the need for normalization, experimental design, or external validation.

The benchmark evidence supports conditional use rather than a hierarchy in which multivariate methods must outperform univariate ones. Covariance estimation is difficult when genes greatly outnumber samples. Scaling determines which genes dominate PCA, and retained-component thresholds may remove biologically relevant directions. External references can add information, but their transferability depends on tissue context, reference construction, and exclusion of benchmark samples. The reports’ disagreement in correlated simulations is a reason to harmonize designs, not to select whichever result is most favorable.

Silver-standard target recovery measures a different property from calibrated differential-expression testing. ChIP-seq binding does not guarantee a transcriptional response in the measured context, and expression-dependent detectability can inflate apparent recovery. Fine expression bins, label-free controls, shuffled-reference controls, and explicit denominators improve interpretation but do not create a gold standard. Reported p-values compare benchmark metrics across experiments or aggregate units; they do not calibrate the CD coefficients themselves. The source benchmark studies were agent-produced and are not treated here as independently validated peer-reviewed evidence.

Several limitations define the present scope. The web engine is not yet unified with the newer package defaults or exact PAEA probability calculation. It supports two groups without a covariate design matrix, donor blocking, or mixed effects. Large local notebook examples exceed its web limits. Custom and built-in libraries have fixed size limits and require matching identifiers. Public application access and in-memory processing do not establish a security certification. The paper does not benchmark nonlinear single-cell methods against CD; those methods are included to clarify the taxonomy and may target different experimental questions. Package names and release metadata may evolve.

A future methodological release should synchronize web, Python, and R semantics, with fixtures covering normalization and probability calculations. Benchmark revisions should predefine contrasts, report expression-controlled and raw metrics, retain failure cases, and evaluate uncertainty across independent biological units. Any external-correlation extension should be labeled separately and validated before being exposed as a routine analysis option. Such changes should preserve reproducibility of historical results rather than silently replacing their interpretation.

## Conclusions

CD2 and PAEA2 combine geometric gene ranking, gene-set analysis, local package access, programmatic interfaces, and education in one research resource. The accompanying benchmark presentation documents where preprocessing and dependence structure change apparent performance, without claiming universal superiority. Explicit implementation provenance and interpretation limits make the platform useful for exploratory transcriptomic analysis and for future reproducible comparisons.

## Availability and acknowledgments

The public application is https://cd2.k8s.maayanlab.cloud and its source is https://github.com/MaayanLab/CD2. The site hosts the notebook, tutorial dataset, package source snapshots, benchmark figure downloads, and provenance record. The upstream hackathon repository required authenticated access at retrieval; public snapshots on the resource provide access to the integrated materials. Ma’ayan Lab and the Mount Sinai Center for Bioinformatics are credited for the resource. The original CD and PAEA authors and the contributors to the source tutorial, packages, and benchmark reports are acknowledged. A final author list, contribution statement, funding statement, and submission metadata require confirmation by the research team; none is inferred from software commit access.

## Table 1. Differential-expression method taxonomy

| Category | Examples | Interpretation |

|---|---|---|

| Linear / gene-wise | Welch t; SAM; limma; limma-voom | Per-gene mean contrasts or linear models on the working scale. Empirical-Bayes sharing is not explicit joint-gene covariance modeling. [3,4,7] |

| Generalized linear / gene-wise | DESeq2; edgeR; MAST | Gene-wise negative-binomial or two-part GLMs. The predictor is linear on the link scale; multiple covariates do not make the response multivariate. [5,6,8] |

| Linear / multivariate | Characteristic Direction; LDA and ridge discriminant variants | A linear separating direction uses covariance or shared gene geometry. CD coefficients rank contributions rather than provide calibrated per-gene tests. [1] |

| Nonlinear / gene-wise | tradeSeq | Gene-wise negative-binomial additive models use smooth nonlinear functions of pseudotime. Basis coefficients enter linearly, but the trajectory is nonlinear in pseudotime. [9] |

| Nonlinear / multivariate representation | scVI with Bayesian DE; lvm-DE | Neural latent-variable models jointly learn across genes; DE outputs remain gene-specific. Conditional count factorization does not remove the shared nonlinear representation. [10,11] |

| Outside a strict linear/nonlinear model split | Wilcoxon rank-sum; distribution-based tests | Univariate nonparametric tests operate on ranks or distributions. They should not be called neural or covariance-aware methods merely because they are not linear regressions. |

## Figures

### Figure 1. Gene standardization closes the microarray gap.

![Per-experiment normalized enrichment score differences between CD variants and limma in microarray TF perturbations](https://cd2.k8s.maayanlab.cloud/benchmarks/microarray.png)

Source: Claude Code benchmark, Figure 3. Each dot is an experiment’s NES difference from limma; black bars mark medians and labels give win rates and paired Wilcoxon p-values. The collection contains 367 experiments, with 321 ChEA and 155 ENCODE evaluable comparisons; external-reference variants use smaller subsets. Positive differences favor the plotted method. NES is rank-based recovery of ChIP-seq targets, not gene-level significance.

### Figure 2. Dependence structure changes simulated recovery.

![Four bridge plots compare ranked target recovery in matched correlated and independent RNA-seq simulations](https://cd2.k8s.maayanlab.cloud/benchmarks/correlated-counts.png)

Source: Codex benchmark, six-samples-per-group ARCHS4 simulation. Columns contrast correlated counts and matched independent controls. The top row shifts 100 randomly located genes; the bottom row shifts 50 correlated pairs in opposite directions. Both use twofold effects, negative-binomial dispersion 0.15 and ten seeds. Higher bridge curves indicate earlier planted-target recovery. Methods see only simulated samples, not the reference correlation matrix. CD-update here is the pre-0.0.3 implementation.

### Figure 3. A larger RNA-seq follow-up separates gains from controls.

![RummaGEO external co-expression adjustments compared with unadjusted statistics and shuffled controls](https://cd2.k8s.maayanlab.cloud/benchmarks/rummageo.png)

Source: Claude Code report, Figure RG. The panel contains 287 comparisons from 89 GEO series, aggregated into 77 ChEA and 40 ENCODE GEO-series × TF units. Points show differences from limma-voom in absolute-score target-recovery AUC within 200 expression bins. Black markers summarize medians with 95% bootstrap intervals. Context-matched CD-ext gains +0.018 on ChEA (87% wins; paired Wilcoxon p = 10⁻¹⁰), but only +0.004 on ENCODE (57% wins; p = 0.2). These are experimental external-correlation methods, not the deployed web CD2 algorithm.

## References

1. Clark NR, Hu KS, Feldmann AS, et al. The characteristic direction: a geometrical approach to identify differentially expressed genes. BMC Bioinformatics. 2014;15:79. https://doi.org/10.1186/1471-2105-15-79

2. Clark NR, Szymkiewicz M, Wang Z, et al. Principal Angle Enrichment Analysis (PAEA): dimensionally reduced multivariate gene set enrichment analysis tool. IEEE BIBM. 2015:256-262. https://doi.org/10.1109/BIBM.2015.7359689

3. Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43:e47. https://doi.org/10.1093/nar/gkv007

4. Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014;15:R29. https://doi.org/10.1186/gb-2014-15-2-r29

5. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550. https://doi.org/10.1186/s13059-014-0550-8

6. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics. 2010;26:139-140. https://doi.org/10.1093/bioinformatics/btp616

7. Tusher VG, Tibshirani R, Chu G. Significance analysis of microarrays applied to the ionizing radiation response. Proc Natl Acad Sci USA. 2001;98:5116-5121. https://doi.org/10.1073/pnas.091062498

8. Finak G, McDavid A, Yajima M, et al. MAST: a flexible statistical framework for assessing transcriptional changes and characterizing heterogeneity in single-cell RNA sequencing data. Genome Biol. 2015;16:278. https://doi.org/10.1186/s13059-015-0844-5

9. Van den Berge K, Roux de Bezieux H, Street K, et al. Trajectory-based differential expression analysis for single-cell sequencing data. Nat Commun. 2020;11:1201. https://doi.org/10.1038/s41467-020-14766-3

10. Lopez R, Regier J, Cole MB, Jordan MI, Yosef N. Deep generative modeling for single-cell transcriptomics. Nat Methods. 2018;15:1053-1058. https://doi.org/10.1038/s41592-018-0229-2

11. Boyeau P, Regier J, Gayoso A, et al. An empirical Bayes method for differential expression analysis of single cells with deep generative models. Proc Natl Acad Sci USA. 2023;120:e2209124120. https://doi.org/10.1073/pnas.2209124120

12. Ma’ayan Lab. CD2 web application, source code, documentation and analysis engine. 2026. https://github.com/MaayanLab/CD2 . Resource version 2.0.6; accessed 11 December 2026.

13. Ma’ayan Lab contributors. CD2 hackathon tutorial, packages, and two agent-produced benchmark studies. 2026. Repository revision cb40c0ed76dafe0abdf1a68b2254c76cf44d3124. https://github.com/MaayanLab/maayanlab-hackathon-2026-cd2 . Benchmark results are cited reports, not rerun experiments.

14. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995;57:289-300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

15. Lachmann A, Torre D, Keenan AB, et al. Massive mining of publicly available RNA-seq data from human and mouse. Nat Commun. 2018;9:1366. https://doi.org/10.1038/s41467-018-03751-6

16. Kuleshov MV, Jones MR, Rouillard AD, et al. Enrichr: a comprehensive gene set enrichment analysis web server 2016 update. Nucleic Acids Res. 2016;44:W90-W97. https://doi.org/10.1093/nar/gkw377
