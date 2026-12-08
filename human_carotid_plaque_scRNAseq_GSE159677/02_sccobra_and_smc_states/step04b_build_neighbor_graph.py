#!/usr/bin/env python3
"""Build the final15-neighbor graph from the newly trained latent."""
from pathlib import Path
import anndata as ad
import scanpy as sc
HERE=Path(__file__).resolve().parent
def main():
 out=HERE/'results';a=ad.read_h5ad(out/'scCobra_latent.h5ad')
 e=ad.AnnData(obs=a.obs.copy());e.obsm['X_scCobra']=a.obsm['X_scCobra'].copy()
 sc.pp.neighbors(e,n_neighbors=15,use_rep='X_scCobra',random_state=20261009)
 for key in ['connectivities','distances']:a.obsp[key]=e.obsp[key].copy()
 a.uns['neighbors']=dict(e.uns['neighbors'])
 a.write_h5ad(out/'scCobra_neighbors.h5ad',compression='gzip')
if __name__=='__main__':main()
