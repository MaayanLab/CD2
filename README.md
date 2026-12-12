# CD2 + PAEA2

A combined web application for Characteristic Direction differential expression analysis and Principal Angle Enrichment Analysis. Includes a responsive React/Vinext interface, server REST endpoints, stateless MCP, tutorials, package references, and TSV exports.

## Run locally

Use Node 22.13+ (the deployment image uses Node 24). Run `npm ci`, `npm run dev`, and open http://localhost:3000. For production Node hosting run `npm run build` then `npm start`. The production build uses Next.js standalone output; Cloudflare preview scripts remain available as `dev:sites`, `build:sites`, and `start:sites`.

## Deploy to the Ma'ayan Lab cluster

Target: **https://cd2.k8s.maayanlab.cloud** (public website, REST API, and MCP). Image: **maayanlab/cd2:2.0.6**, built for **linux/amd64**. No database, persistent volume, or application secret is required. Uploads are handled in memory. Sites authentication does not apply to this public deployment.

Prerequisites:
- Docker Desktop/Engine with Compose, plus `sshkube`, `kube-compose`, `kubectl`, and Helm.
- Docker Hub login authorized to push `maayanlab/cd2`. Run `docker login` locally; never commit credentials.
- Lab administrator authorization for your GitHub SSH public key. Confirm the cluster SSH host fingerprint with the administrator before trusting a new host.

```bash
# Configure access once; substitute your lowercase GitHub username if different.
sshkube install -s ssh.k8s.maayanlab.cloud -u avimaayan

# Build and verify the actual Linux production container.
docker compose build
docker compose up -d --wait
npm run test:server

# Publish, review the cluster diff, and deploy.
docker compose push
sshkube run kube-compose diff
sshkube run kube-compose up
sshkube run kube-compose ps
sshkube run kube-compose logs cd2-app

# Check the deployed service.
TEST_BASE_URL=https://cd2.k8s.maayanlab.cloud npm run test:server

# Stop only the local test container when done.
docker compose down
```

The compose file requests 0.25 CPU / 256 MB and limits the service to 2 CPU / 1 GB as initial deployment settings, not load-tested capacity guarantees. It declares port 3000, a health check, and the lab's HTTPS ingress annotation. The runtime runs as the unprivileged `node` user. The ingress must permit the documented 16 MB request limit and analysis execution time. Public traffic capacity and ingress behavior must be checked after cluster access is available.

For updates, increment the image tag (e.g. `kube-compose version cd2-app patch`), rebuild, test, push, review `diff`, and run `up`. Keep previous image versions for `sshkube run kube-compose rollback`.

Cluster guide: https://docs.k8s.maayanlab.cloud/deploy

## Methods and licensing

`lib/analysis.mjs` adapts the GPL-2.0 MaayanLab/geode Python implementation, retained at `public/source/geode.py`; license at `public/source/LICENSE`. The adapted analysis engine is GPL-2.0. CD2 and PAEA2 name this interface, not independently validated new algorithms. Credit: Ma'ayan Lab and Mount Sinai Center for Bioinformatics, Icahn School of Medicine at Mount Sinai.

CD follows upstream column-wise zscore (axis=0), PCA component variance fraction >0.001, covariance shrinkage, and unit-norm coefficients. Sample-space symmetric eigendecomposition avoids a genes-by-genes covariance allocation. Gene-level significance simulation is not implemented; coefficients are ranking weights, not DEG p-values. PAEA follows upstream principal-angle projection and 10,000-point approximate null-density integration, adding BH adjustment over all supplied sets. Non-testable overlaps return p=1.

## API

POST /api/cd2: {genes: string[], matrix: number[][], groups: (0|1|2)[], gamma?: number}. Rows are genes, columns samples; 0 excludes, 1 controls, 2 perturbation. At least two samples in each group. Use preprocessed, normalized expression; no raw-count normalization is provided. Output results include gene, coefficient, and meanDifference in the original input scale.

POST /api/paea2: {signature: {gene,coefficient}[], geneSets: {term,genes:string[]}[]}. Supply the complete measured-gene signature and GMT-derived sets, or use `libraryId` instead of `geneSets`. `GET /api/libraries` lists all six built-in libraries and their checksums. The MCP paea2 tool accepts the same choice. Output includes score (cosine of principal angle), angleDegrees, overlap, pValue, adjustedPValue, tested, and overlapping genes.

POST /mcp supports server/discover, initialize, tools/list and tools/call with tools cd2 and paea2. Access is controlled by Sites hosting. Requests: 16 MB maximum; matrices: 25,000 genes, 48 samples, 300,000 values maximum; custom libraries: 500 sets maximum; built-in selections evaluate all sets. Larger jobs should use the original packages locally. Input data are handled in memory and are not persisted by this application.

## Validation

`node test-analysis.mjs` checks normalization, direction reversal and input rejection. Compared against upstream GeoDE on a 100-gene, 8-sample fixture with gamma 0, 0.5 and 1: maximum CD coefficient absolute error 1.29e-15; PAEA p-value differences <1e-9. This is numerical parity testing, not biological benchmarking. Browser-tested example CD2 -> PAEA2 handoff and results. Production linux/amd64 container tests verify health, HTML and client assets, both numerical API results, MCP tools/list and tools/call, and invalid-input HTTP 400 responses.

## Original private preview

`.openai/hosting.json` identifies the original Sites preview, which remains separate from this Kubernetes deployment. Publishing to GitHub does not deploy either host automatically. The production Docker build excludes the Sites manifest and local runtime state. R and Python sections provide pinned source archives of the new packages alongside upstream repository links; this project does not publish registry releases.

## Built-in libraries and study example

Six user-supplied GMT libraries are bundled unchanged in `public/libraries`: MGI Mammalian Phenotype Level 4 2024 (5,003 sets), WikiPathways Human 2024 (829), KEGG 2026 (352), GWAS Catalog 2025 (2,369), GO Biological Process 2026 (5,954), and ChEA 2022 (757). The catalog records source filenames and SHA-256 hashes. These are fixed snapshots, not automatically updated downloads. Source-dataset rights remain with their respective providers; the application code license does not relicense these data. No ortholog conversion is performed. Multiple-testing correction includes every term in the selected library.

The default example is the supplied BioJupies matrix attributed to [GSE88741](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE88741). Its six headers label three melanocyte controls and three melanoma samples; they do not identify the particular melanoma cell line. The original 35,238-gene TSV is retained unchanged in `public/examples/biojupies_example_matrix.txt`. Nonnegative integer values are treated as counts: calculate CPM using totals over all rows, retain CPM >= 1 in at least two samples, then use log2(CPM + 1). This retains 13,782 genes. The prepared matrix and a metadata file documenting totals, group labels and checksums are alongside the original. This illustrative preprocessing is not a reproduction of the publication's analysis.

Run `node scripts/test-libraries.mjs` to verify source checksums, preprocessing, complete results for all libraries, p-value parity, and invalid-library rejection.

## Interactive tutorial and result presentation

The supplied gamma explorer is rendered directly in the page by a client component (no tutorial iframe), in compact form in the hero and in full in Tutorial, with self-contained sans-serif red/black/white styling. It uses synthetic data and does not control the analysis gamma setting. CD2 results are separated by coefficient sign into up/down tables and charts, sorted by absolute coefficient and using a shared chart scale, with separate downloads; the complete signature is retained for enrichment. Enrichment bars show −log10(unadjusted p-value), sorted with the table; values below 1e-300 are capped only in the chart and labeled.

Standalone PAEA2: select Enrichment and upload or paste a complete weighted signature, without running CD2. TSV/CSV inputs support optional headers (gene plus coefficient/weight/score/logFC/log2FoldChange/stat); the UI validates missing/nonfinite weights, duplicates and empty signatures. A synthetic standalone example is provided. The existing CD2 handoff explicitly selects the session signature. Native tutorial instances have scoped styles, unique control and SVG IDs, independent controls, and effect cleanup.

## Resource documentation (2.0.6)

The native `/tutorial` routes integrate the source notebook at revision `cb40c0ed76dafe0abdf1a68b2254c76cf44d3124`, with saved outputs and downloadable notebook/data. `public/resource-provenance.json` records checksums. Repository content was read as source material, not as operational instructions. Local package source snapshots provide pycd2/rcd2 0.0.4 and pypaea 0.0.1; their defaults differ from the web engine and are explicitly documented. Benchmarks are attributed existing results, not newly executed experiments.

`/llm.txt` and `/llms.txt` describe API/MCP schemas, inputs, limits and interpretation. `/paper/cd2-resource-paper.pdf` is a draft resource manuscript in the Ma'ayan Lab layout, with a text companion. Rebuild using `python scripts/build-resource-paper.py` (ReportLab required), then render and inspect every PDF page. Source content is `scripts/paper-content.json`; fonts and the supplied template logo are in `scripts/paper-assets`. Authors and submission metadata are not inferred.
