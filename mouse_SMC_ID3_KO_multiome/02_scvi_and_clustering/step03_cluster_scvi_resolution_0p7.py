import scanpy as sc
from pathlib import Path
HERE=Path(__file__).resolve().parent
OUT=HERE/'results'

adata = sc.read_h5ad(OUT/'ID3_GEX_SMC_label_scvi.h5ad')
adata

sc.pp.neighbors(adata, use_rep="X_scVI")
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.7)

adata.write(OUT/'ID3_GEX_SMC_label_scvi_scanpy_07.h5ad')
