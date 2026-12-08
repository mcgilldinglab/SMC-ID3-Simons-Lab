# ID3 in atherosclerosis

Analysis code for the manuscript, organized by dataset and analysis. Each
analysis folder contains numbered scripts and writes its outputs to `results/`.

| Dataset | Analyses |
| --- | --- |
| Human carotid plaque scRNA-seq (GSE159677) | SMC clustering, contractile programme scoring, DEG and CD68-positive cytokine expression |
| Mouse lineage-traced SMC scRNA-seq (GSE141031) | SMC clustering, contractile programme scoring and DEG |
| Mouse ascending aorta scRNA-seq | QC, clustering, cytokine detection and CellChat |
| Mouse SMC multiome | RNA clustering, DEG, pathway enrichment, RNA velocity and RNA–ATAC programmes |
| Human plaque microarray (GSE163154) | Limma differential expression |
| Human plaque RNA-seq (GSE120521) | Paired limma differential expression |
| Human SMC ID3 knockdown bulk RNA-seq | DESeq2 differential expression and GSEA |
| Cross-dataset analyses | Human–mouse Bayesian network, ascending-aorta SMC mapping and human plaque signature scores |

## Run an analysis

Place the processed counts and reference files in `input_data/` at the paths
used by the scripts. See [Software](environment/README.md) for the analysis
environments. Run the numbered steps in each dataset directory in order.
The scripts under `cross_dataset/` use the outputs of their source datasets.

For the ID3-knockdown differential expression and GSEA workflow, run the
following from the repository root.

```sh
Rscript human_SMC_ID3_KD_bulk_RNAseq/01_differential_expression/step01_assemble_counts.R
Rscript human_SMC_ID3_KD_bulk_RNAseq/01_differential_expression/step02_run_DESeq2.R
Rscript human_SMC_ID3_KD_bulk_RNAseq/02_pathway_enrichment/step03_run_GSEA.R
```

For CellChat, export the inputs with step 05, run `step06_run_CellChat.R`
once with argument `103` and once with `105`, then run step 08.
For the Bayesian network, `step03_run_network_pipeline.sh` runs the fitting
and summary steps after the network inputs have been prepared.

Raw-read recipes are in `00_raw_to_counts/` for the mouse ascending aorta,
mouse SMC multiome and human SMC knockdown bulk RNA-seq datasets. For the
bulk dataset, use the original provider reference and merged,
duplicate-marked BAMs for the featureCounts step. Public cohorts start
from their deposited counts or expression matrices.

## Pathway enrichment

For the mouse multiome cluster-specific analysis (Fig. 7H), the C3- and
C6-specific upregulated gene lists were submitted manually to
[ToppFun](https://toppgene.cchmc.org/) on 2025-05-21 with the default background.

For Fig. S20, `step10a_run_toppfun_api.py` submits the ortholog-mapped
upregulated gene lists to the ToppFun API using the service's current annotations.
