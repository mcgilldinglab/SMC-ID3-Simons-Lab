"""Export CellChat inputs from count-derived atlas and SMC labels."""
from pathlib import Path
import gzip
import anndata as ad
import pandas as pd
import numpy as np
from scipy.io import mmwrite
HERE=Path(__file__).resolve().parent
def main():
    a=ad.read_h5ad(HERE.parent/'02_all_cell_annotation/results/Ascending_all_cells_FINAL.h5ad')
    s=ad.read_h5ad(HERE.parent/'03_smc_subclustering/results/Ascending_SMC_only_scCobra_Leiden.h5ad')
    meta=a.obs.copy();meta['cellchat_label']=meta.main_Leiden.astype(str)
    meta.loc[s.obs_names,'cellchat_label']=s.obs.smc_only_cluster.astype(str)
    raw=a.layers['counts'].tocsr();lib=np.asarray(raw.sum(1)).ravel().astype(float)
    for sid in ['103','105']:
        ids=np.flatnonzero(meta['sample'].astype(str).eq(sid))
        x=raw[ids].astype(np.float64).multiply((1e4/lib[ids])[:,None]).tocsr();x.data=np.log1p(x.data)
        out=HERE/'results/inputs'/sid;out.mkdir(parents=True,exist_ok=True)
        with gzip.open(out/'logCP10k_gene_by_cell.mtx.gz','wb') as f:mmwrite(f,x.T)
        pd.DataFrame({'gene':a.var_names}).to_csv(out/'genes.tsv',sep='\t',index=False)
        pd.DataFrame({'barcode':a.obs_names[ids]}).to_csv(out/'barcodes.tsv',sep='\t',index=False)
        meta.iloc[ids].to_csv(out/'metadata.tsv',sep='\t',index_label='barcode')
if __name__=='__main__':main()
