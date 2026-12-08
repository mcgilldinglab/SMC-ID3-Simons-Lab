"""Prepare the original uncorrected HVG/PCA input for scCobra."""
from pathlib import Path
import anndata as ad
import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse
HERE=Path(__file__).resolve().parent
def main():
    out=HERE/'results';out.mkdir(parents=True,exist_ok=True)
    a=ad.read_h5ad(HERE.parent/'01_qc_and_smc_selection/results/SMC_counts_log1p.h5ad')
    a.X=sparse.csr_matrix(a.X,dtype=np.float64)
    keep=(np.asarray((a.X>0).sum(0)).ravel()>0)&~a.var_names.str.upper().str.startswith('ERCC')
    a=a[:,keep].copy();a.uns['log1p']={'base':None}
    sc.pp.highly_variable_genes(a,flavor='seurat',n_top_genes=min(2000,a.n_vars-1))
    h=a[:,a.var.highly_variable].copy()
    sc.pp.scale(h,max_value=10)
    sc.tl.pca(h,n_comps=min(30,h.n_obs-2,h.n_vars-2),svd_solver='arpack',random_state=20261009)
    a.obsm['X_pca']=h.obsm['X_pca'].copy()
    pd.DataFrame({'gene':a.var_names[a.var.highly_variable]}).to_csv(out/'training_HVGs.csv',index=False)
    a.write_h5ad(out/'SMC_HVG_input.h5ad',compression='gzip')
if __name__=='__main__':main()
