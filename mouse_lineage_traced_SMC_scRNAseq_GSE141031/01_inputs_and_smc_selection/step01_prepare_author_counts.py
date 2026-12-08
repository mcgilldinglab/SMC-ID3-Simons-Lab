"""Reconstruct the author-retained SMC expression matrix from integer UMI tables."""
from pathlib import Path
import gzip,re
import anndata as ad
import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[2]
INPUT=ROOT/'input_data/mouse_lineage_traced_SMC_scRNAseq_GSE141031/source_inputs'
OUT=Path(__file__).resolve().parent/'results'
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    wl=pd.read_csv(INPUT/'author_cell_whitelist.csv')
    files=pd.read_csv(INPUT/'author_count_files.csv').set_index('month')
    months = (0, 1, 2, 4)
    symbols={}
    with gzip.open(INPUT/'gencode.vM15.annotation.gtf.gz','rt') as f:
        for line in f:
            if line.startswith('#'):continue
            t=line.rstrip().split('\t')
            if t[2]!='gene':continue
            attrs=dict(re.findall(r'(\w+) "([^"]*)"',t[8]))
            symbols[attrs['gene_id'].split('.')[0]]=attrs['gene_name']
    raw=[];norm=[]
    for month in months:
        d=pd.read_csv(INPUT/'author_counts'/files.loc[month,'author_raw_filename'],sep='\t',index_col=0)
        obs=wl.loc[wl.month.eq(month)].copy().set_index('cell_id')
        c=sparse.csr_matrix(d.loc[:,obs.barcode].to_numpy().T,dtype=np.float64)
        var=pd.DataFrame(index=d.index.astype(str))
        var['gene_symbol']=[symbols.get(g.split('.')[0],g.split('.')[0]) for g in var.index]
        a=ad.AnnData(c,obs=obs,var=var)
        a=a[:,~a.var.gene_symbol.isin(['eGFP','tdTomato','Apoe','Tgfbr2'])].copy()
        a.obs['normalization_total_endogenous_UMI']=np.asarray(a.X.sum(1)).ravel()
        b=a.copy();sc.pp.normalize_total(b,target_sum=1e4,exclude_highly_expressed=False);sc.pp.log1p(b)
        raw.append(a);norm.append(b)
    common=[g for g in norm[0].var_names if all(g in z.var_names for z in norm)]
    a=ad.concat([z[:,common] for z in raw],join='inner',merge='same')[wl.cell_id].copy()
    b=ad.concat([z[:,common] for z in norm],join='inner',merge='same')[wl.cell_id].copy()
    keep=np.asarray((a.X>0).sum(0)).ravel()>=3
    a=a[:,keep].copy();b=b[:,keep].copy()
    # Preserve the uncollapsed stable-ID counts required by the final joint model.
    # Normalization denominators include every endogenous source feature before restriction.
    identity=a.copy()
    identity.var['ensembl_stable_id']=[str(g).split('.')[0] for g in identity.var_names]
    identity.layers['counts']=identity.X.copy()
    identity.X=b.X.copy()
    identity.write_h5ad(OUT/'SMC_gene_ID_counts_log1p.h5ad',compression='gzip')
    # Match the original symbol-level collapse before the final SMC workflow.
    genes=pd.Index(sorted(b.var.gene_symbol.astype(str).unique()),name='gene')
    mapper=sparse.csr_matrix((np.ones(b.n_vars),(np.arange(b.n_vars),genes.get_indexer(b.var.gene_symbol))),shape=(b.n_vars,len(genes)))
    c=(a.X@mapper).tocsr().astype(np.float32)
    x=c.multiply(1e4/b.obs.normalization_total_endogenous_UMI.to_numpy()[:,None]).tocsr()
    x.data=np.log1p(x.data)
    out=ad.AnnData(x,obs=b.obs.copy(),var=pd.DataFrame(index=genes),layers={'counts':c})
    out.uns['log1p']={'base':None}
    out.obs['condition']=pd.Categorical(out.obs.condition,categories=['0m','1m','2m','4m'],ordered=True)
    out.write_h5ad(OUT/'SMC_counts_log1p.h5ad',compression='gzip')
if __name__=='__main__':main()
