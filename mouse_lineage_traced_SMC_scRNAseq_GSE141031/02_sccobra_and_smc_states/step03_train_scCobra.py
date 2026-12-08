"""Train the registered scCobra model from count-derived HVG expression."""
from pathlib import Path
import os
# The native human/mouse scCobra fits used CPU execution and two Torch threads.
os.environ["CUDA_VISIBLE_DEVICES"]=""
os.environ.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="2",OMP_NUM_THREADS="2",NUMBA_NUM_THREADS="2")
import importlib
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
HERE=Path(__file__).resolve().parent
def main():
    out=HERE/'results';out.mkdir(parents=True,exist_ok=True)
    a=ad.read_h5ad(out/'SMC_HVG_input.h5ad')
    genes=a.var_names[a.var.highly_variable.astype(bool)]
    x=a[:,genes].X
    x=x.toarray() if sparse.issparse(x) else np.asarray(x)
    b=ad.AnnData(np.asarray(x,dtype=np.float32),obs=a.obs.copy(),var=pd.DataFrame(index=genes))
    import torch
    torch.set_num_threads(2);torch.set_num_interop_threads(1)
    f=importlib.import_module('scCobra.function')
    result=f.scCobra(b,batch_name='sample_id',processed=True,batch_size=64,lr=.0002,max_iteration=30000,
        seed=124,outdir=str(out/'native_scCobra'),ignore_umap=True,show=False,assess=False,num_workers=0)
    if result is None:result=ad.read_h5ad(out/'native_scCobra/adata.h5ad')
    a.obsm['X_scCobra']=result.obsm['latent'].copy()
    a.write_h5ad(out/'scCobra_latent.h5ad',compression='gzip')
if __name__=='__main__':main()
