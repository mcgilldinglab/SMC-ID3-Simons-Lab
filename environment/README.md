# Software

Use the Python or R environment listed for each analysis. The
`requirements-*.txt` files list the Python packages.

- Human carotid whole-cell clustering and UMAP use Seurat 5.0.0 and uwot 0.2.3.
- The human carotid and mouse lineage-traced SMC count and HVG preparation
  steps, the human SMC neighbor graph (step 04b), the contractile programme
  scores and mouse multiome RNA QC use Scanpy 1.11.2 (`requirements-analysis.txt`).
- The human and lineage-traced mouse scCobra fits, UMAP, Leiden and Wilcoxon
  steps use Scanpy 1.9.1 (`requirements-legacy-hm-scvi.txt`). Use an Intel CPU for the GSE141031 fit and graph.
  The mouse multiome UMAP before batch correction, scVI (0.19.0),
  Leiden and Wilcoxon steps also use this environment.
- Human plaque signature scoring uses `requirements-signature.txt` with Scanpy 1.9.1.
- The ascending aorta and joint scCobra fits use Python 3.12 and PyTorch
  2.7.1 with a CUDA GPU. CellChat uses R 4.3.3 and CellChat 2.1.2.
- RNA velocity uses scVelo 0.3.3 and CellDancer 1.1.7.
- The Bayesian network uses bnlearn 5.1. The plaque analyses use limma 3.58.1.
- The ID3 knockdown analysis uses DESeq2 1.46.0, apeglm 1.28.0,
  clusterProfiler 4.14.0, ReactomePA 1.50.0 and fgsea 1.32.2. Its gene sets
  use org.Hs.eg.db 3.20.0, reactome.db 1.89.0 and MSigDB Hallmark 2025.1.Hs.
