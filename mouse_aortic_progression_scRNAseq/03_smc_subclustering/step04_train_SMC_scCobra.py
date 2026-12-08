"""Fit the registered scCobra model and graph for whole-cluster selected SMCs."""
from pathlib import Path
import importlib
import anndata as ad
import scanpy as sc
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
def main():
    out=HERE/'results';out.mkdir(parents=True,exist_ok=True)
    a=ad.read_h5ad(HERE.parent/'02_all_cell_annotation/results/Ascending_all_cells_FINAL.h5ad')
    a=a[a.obs.main_Leiden.isin(['A0','A2','A4','A5','A6'])].copy()
    a.obs['main_leiden_parent']=a.obs.main_Leiden
    sc.pp.highly_variable_genes(a,flavor='seurat_v3',n_top_genes=2000,layer='counts',batch_key='sample',subset=False)
    a.obs['sample']=pd.Categorical(a.obs['sample'].astype(str),categories=['103','105'])
    cp=ad.AnnData(a.layers['counts'].copy(),obs=a.obs[['sample']].copy(),var=pd.DataFrame(index=a.var_names.copy()))
    sc.pp.normalize_total(cp,target_sum=10000);sc.pp.log1p(cp)
    hv=a.var.highly_variable.astype(bool)
    b=ad.AnnData(np.asarray(cp[:,hv].X.toarray(),dtype=np.float32),obs=a.obs[['sample']].copy(),var=pd.DataFrame(index=a.var_names[hv]))
    import torch
    torch.set_num_threads(2);torch.set_num_interop_threads(2);sc.settings.n_jobs=2
    # Native NumPy2 compatibility alias; this does not change numeric values.
    if not hasattr(np,'Inf'):np.Inf=np.inf
    f=importlib.import_module('scCobra.function')
    result=f.scCobra(b,batch_name='sample',processed=True,batch_size=64,lr=.0002,max_iteration=30000,seed=124,gpu=0,
        outdir=str(out/'native_scCobra'),ignore_umap=True,show=False,assess=False,num_workers=0,eval=False)
    if result is None:result=ad.read_h5ad(out/'native_scCobra/adata.h5ad')
    a.obsm['X_scCobra']=result.obsm['latent'].astype(np.float32)
    sc.pp.neighbors(a,n_neighbors=15,use_rep='X_scCobra',random_state=20261009)
    sc.tl.umap(a,min_dist=.5,random_state=20261009)
    sc.tl.leiden(a,resolution=.5,key_added='scCobra_cluster',flavor='leidenalg',directed=True,n_iterations=-1,random_state=20261009)
    a.obs['smc_only_cluster']='S'+a.obs.scCobra_cluster.astype(str)
    a.write_h5ad(out/'Ascending_SMC_only_scCobra_Leiden.h5ad',compression='gzip')
    a.obs.to_csv(out/'SMC_cell_metadata.csv.gz',index_label='cell_id')
if __name__=='__main__':main()
