"""Select SMCs from count-derived broad clusters using the published marker gate."""
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent/'results'
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    a=ad.read_h5ad(ROOT/'input_data/human_carotid_plaque_scRNAseq_GSE159677/source_inputs/GSE159677_all_cells_counts_audited.h5ad')
    m=pd.read_csv(OUT/'broad/results/broad_cell_metadata_umap.csv',index_col='cell_id')
    a=a[m.index].copy()
    a.obs['source_broad_cluster']=m.broad_cluster.astype(str)
    a.obs['sample_id']=m.sample_id
    a.obs['donor_id']=m.donor
    a.obs['condition']=m.condition
    names=a.var.gene_symbol.astype(object).fillna(pd.Series(a.var_names,index=a.var_names)).astype(str)
    names=names.where(names.ne(''),pd.Series(a.var_names,index=a.var_names))
    genes=pd.Index(pd.unique(names))
    mapper=sparse.csr_matrix((np.ones(a.n_vars),(np.arange(a.n_vars),genes.get_indexer(names))),shape=(a.n_vars,len(genes)))
    c=(sparse.csr_matrix(a.X,dtype=np.float64)@mapper).tocsr()
    total=np.asarray(c.sum(1)).ravel()
    x=(sparse.diags(1e4/total)@c).tocsr()
    # Match the original float32 log-expression precision retained in its float64 matrix.
    x.data=np.log1p(x.data).astype(np.float32).astype(np.float64)
    b=ad.AnnData(x,obs=a.obs.copy(),var=pd.DataFrame(index=genes))
    b.layers['counts']=c;b.obs['library_total_source_features']=total
    b.uns['log1p']={'base':None}
    rows=[];selected=[]
    for cl in sorted(set(b.obs.source_broad_cluster)):
        idx=b.obs.source_broad_cluster.eq(cl).to_numpy()
        supported=[]
        for gene in ['CALD1','MYL9','TAGLN']:
            v=b[idx,[gene]].X.toarray().ravel()
            pct=100*(v>0).mean();mean=v.mean()
            supported.append(pct>80 and mean>2)
            rows.append(dict(cluster=cl,gene=gene,pct_detected=pct,mean_log1pCP10k=mean))
        if all(supported):selected.append(cl)
    # Keep the count-derived all-cell scaffold for the independent S1 display branch.
    b.obs['selected_SMC']=b.obs.source_broad_cluster.isin(selected)
    allcells=b.copy();allcells.X=allcells.X.astype(np.float32)
    allcells.write_h5ad(OUT/'all_cells_counts_log1p.h5ad',compression='gzip')
    b=b[b.obs.source_broad_cluster.isin(selected)].copy()
    b=b[:,~b.var_names.str.startswith('ERCC')].copy()
    b.write_h5ad(OUT/'SMC_counts_log1p.h5ad',compression='gzip')
if __name__=='__main__':main()
