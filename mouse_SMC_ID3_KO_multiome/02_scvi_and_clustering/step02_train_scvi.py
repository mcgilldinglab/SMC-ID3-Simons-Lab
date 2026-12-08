"""Train the original scVI model from step01 SMC counts."""
from pathlib import Path
import scanpy as sc
import scvi
HERE=Path(__file__).resolve().parent
OUT=HERE/'results';OUT.mkdir(parents=True,exist_ok=True)
adata_orig = sc.read_h5ad(HERE.parent/'01_reporter_selection_and_rna_qc/results/SMC_counts.h5ad')
adata = adata_orig[adata_orig.obs["sample"] != "Unknown"].copy()
print(adata)
# sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)

adata.layers["counts"] = adata.X.copy()  # preserve counts
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)
adata.raw = adata  # freeze the state in `.raw`

sc.pp.highly_variable_genes(
    adata,
    n_top_genes=2000,
    subset=True,
    layer="counts",
    flavor="seurat_v3",
    batch_key="sample"
)

scvi.model.SCVI.setup_anndata(
    adata,
    layer="counts",
    batch_key = "sample",
)

model = scvi.model.SCVI(adata)

model.train()

SCVI_LATENT_KEY = "X_scVI"

latent = model.get_latent_representation()
adata.obsm[SCVI_LATENT_KEY] = latent

model.save(str(OUT/'scvi_model'),overwrite=True,save_anndata=True)
adata.write(OUT/'ID3_GEX_SMC_label_scvi.h5ad')
