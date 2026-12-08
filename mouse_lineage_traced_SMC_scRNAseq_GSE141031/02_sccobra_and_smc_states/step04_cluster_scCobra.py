"""Compute the final scCobra graph, UMAP and SMC subclusters."""
from pathlib import Path
import scanpy as sc
import pandas as pd
HERE=Path(__file__).resolve().parent
def main():
    out=HERE/'results';a=sc.read_h5ad(out/'scCobra_latent.h5ad')
    sc.pp.neighbors(a,n_neighbors=15,use_rep='X_scCobra',random_state=20261009)
    sc.tl.umap(a,random_state=20261009,min_dist=.5)
    sc.tl.leiden(a,resolution=.5,random_state=20261009,key_added='leiden_scCobra',directed=True,n_iterations=-1)
    labels=['SC'+str(x) for x in sorted(map(int,a.obs.leiden_scCobra.unique()))]
    a.obs['SMC_subcluster']=pd.Categorical('SC'+a.obs.leiden_scCobra.astype(str),categories=labels,ordered=True)
    a.write_h5ad(out/'SMC_scCobra.h5ad',compression='gzip')
    a.obs.to_csv(out/'SMC_cell_metadata.csv.gz',index_label='cell_id')
if __name__=='__main__':main()
