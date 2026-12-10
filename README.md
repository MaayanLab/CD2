# CD2 + PAEA2

A combined web application for Characteristic Direction differential expression analysis and Principal Angle Enrichment Analysis. Includes a responsive React/Vinext interface, server REST endpoints, stateless MCP, tutorials, package references, and TSV exports.

## Run

Use Node 22.13+ (tested with Node 24). Run `npm install`, then `npm run dev`. Run `npm run build` for the Cloudflare Worker build. Hosting configuration is in `.openai/hosting.json`; `worker/index.ts` is the server entry.

## Methods and licensing

`lib/analysis.mjs` adapts the GPL-2.0 MaayanLab/geode Python implementation, retained at `public/source/geode.py`; license at `public/source/LICENSE`. The adapted analysis engine is GPL-2.0. CD2 and PAEA2 name this interface, not independently validated new algorithms. Credit: Ma'ayan Lab and Mount Sinai Center for Bioinformatics, Icahn School of Medicine at Mount Sinai.

CD follows upstream column-wise zscore (axis=0), PCA component variance fraction >0.001, covariance shrinkage, and unit-norm coefficients. Sample-space symmetric eigendecomposition avoids a genes-by-genes covariance allocation. Gene-level significance simulation is not implemented; coefficients are ranking weights, not DEG p-values. PAEA follows upstream principal-angle projection and 10,000-point approximate null-density integration, adding BH adjustment over all supplied sets. Non-testable overlaps return p=1.

## API

POST /api/cd2: {genes: string[], matrix: number[][], groups: (0|1|2)[], gamma?: number}. Rows are genes, columns samples; 0 excludes, 1 controls, 2 perturbation. At least two samples in each group. Use preprocessed, normalized expression; no raw-count normalization is provided. Output results include gene, coefficient, and meanDifference in the original input scale.

POST /api/paea2: {signature: {gene,coefficient}[], geneSets: {term,genes:string[]}[]}. Supply the complete measured-gene signature and GMT-derived sets. Output includes score (cosine of principal angle), angleDegrees, overlap, pValue, adjustedPValue, tested, and overlapping genes.

POST /mcp supports server/discover, initialize, tools/list and tools/call with tools cd2 and paea2. Access is controlled by Sites hosting. Requests: 16 MB maximum; matrices: 25,000 genes, 48 samples, 300,000 values maximum; libraries: 500 sets maximum. Larger jobs should use the original packages locally. Input data are handled in memory and are not persisted by this application.

## Validation

`node test-analysis.mjs` checks normalization, direction reversal and input rejection. Compared against upstream GeoDE on a 100-gene, 8-sample fixture with gamma 0, 0.5 and 1: maximum CD coefficient absolute error 1.29e-15; PAEA p-value differences <1e-9. This is numerical parity testing, not biological benchmarking. Browser-tested example CD2 -> PAEA2 handoff and results. MCP tools/list verified.

## Deployment

The included Sites manifest points to the new private preview; it does not replace maayanlab.net. To deploy to another host, configure the Worker build for that host and its access policy. R and Python sections link to existing GeoDE packages; this project does not publish new package versions.
