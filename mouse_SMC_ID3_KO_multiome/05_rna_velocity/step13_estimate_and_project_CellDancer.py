"""Fit CellDancer velocities using the scVelo moments and atlas coordinates."""
from pathlib import Path
import os

import celldancer as cd
import celldancer.utilities as cdutil
import pandas as pd
import scanpy as sc

out = Path(__file__).resolve().parent / 'results'
out.mkdir(parents=True, exist_ok=True)
os.chdir(out)
adata = sc.read_h5ad('ID3_loom_scvclean.h5ad')
cdutil.adata_to_df_with_embed(
    adata, us_para=['Mu', 'Ms'], cell_type_para='leiden',
    embed_para='X_umap', save_path='ID3_celldancer_input.csv',
    gene_list=list(adata.var_names),
)
cell_type_u_s = pd.read_csv('ID3_celldancer_input.csv')
gene_list = list(set(cell_type_u_s['gene_name']))
loss, fitted = cd.velocity(
    cell_type_u_s, gene_list=gene_list, permutation_ratio=0.125, n_jobs=16,
)
fitted.to_csv('CellDancer_estimation.csv', index=False)
loss.to_csv('CellDancer_training_loss.csv', index=False)
