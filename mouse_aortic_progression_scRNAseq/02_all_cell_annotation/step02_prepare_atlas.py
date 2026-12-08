"""Merge count-derived QC objects and preserve native biological expression."""
from pathlib import Path
import anndata as ad
import scanpy as sc
import pandas as pd
import numpy as np
HERE=Path(__file__).resolve().parent
def main():
    out=HERE/'results';out.mkdir(parents=True,exist_ok=True)
    parts=[ad.read_h5ad(HERE.parent/'01_qc/results'/(sid+'_QC_counts.h5ad')) for sid in ['103','105']]
    var=pd.concat([x.var for x in parts]);var=var.loc[~var.index.duplicated()]
    a=ad.concat(parts,join='outer',merge=None,fill_value=0,index_unique=None)
    a.var=var.loc[a.var_names].copy();a.obs['sample']=pd.Categorical(a.obs['sample'],categories=['103','105'])
    a.layers['counts']=a.X.copy()
    target=float(np.median(np.asarray(a.X.sum(1)).ravel()))
    sc.pp.normalize_total(a);sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a,n_top_genes=2000,flavor='seurat_v3',layer='counts',batch_key='sample',subset=False)
    a.raw=a.copy()
    a.uns['native_normalization_target']=target
    a.write_h5ad(out/'Ascending_HVG_input.h5ad',compression='gzip')
if __name__=='__main__':main()
