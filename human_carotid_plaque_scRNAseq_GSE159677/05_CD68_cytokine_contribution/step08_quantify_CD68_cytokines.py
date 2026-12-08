"""Quantify cytokine expression in CD68-RNA-positive cells from UMI counts."""
from pathlib import Path
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "2"
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

O=Path(__file__).resolve().parent/'results'
O.mkdir(parents=True,exist_ok=True)
ROOT=Path(__file__).resolve().parents[2]
RAW=ROOT/'input_data/human_carotid_plaque_scRNAseq_GSE159677/source_inputs/GSE159677_all_cells_counts_audited.h5ad'
GENES=['IL1B','IL18','TNF','IL16','IFNG','IL6','IL1A']

def main():
    r=ad.read_h5ad(RAW,backed='r')
    keys=['CD68']+GENES
    idx=np.flatnonzero(r.var.gene_symbol.isin(keys).to_numpy())
    v=r[:,idx].X
    v=v.toarray() if sparse.issparse(v) else np.asarray(v)
    symbols=r.var.gene_symbol.iloc[idx].astype(str)
    d=r.obs[['condition']].copy()
    # Apply RNA QC to all cells using detected genes and mitochondrial UMIs.
    mt=r.var.gene_symbol.astype(object).fillna('').astype(str).str.startswith('MT-').to_numpy()
    totals=[];detected=[];mito=[]
    for start in range(0,r.n_obs,1024):
        z=sparse.csr_matrix(r[start:start+1024,:].X)
        totals.extend(np.asarray(z.sum(1)).ravel())
        detected.extend(np.asarray((z>0).sum(1)).ravel())
        mito.extend(np.asarray(z[:,mt].sum(1)).ravel())
    d['total_counts']=totals;d['n_genes_by_counts']=detected
    d['pct_counts_mt']=100*np.asarray(mito)/np.asarray(totals)
    d['passes_qc']=(d.n_genes_by_counts>=200)&(d.n_genes_by_counts<=4000)&(d.pct_counts_mt<=10)
    for gene in keys:
        d[gene+'_UMI']=np.asarray(v[:,symbols.eq(gene).to_numpy()],dtype=np.int64).sum(axis=1)
    d['CD68_RNA_positive']=d.CD68_UMI>0
    r.file.close()
    rows=[]
    eligible=d.passes_qc.to_numpy()
    for condition in ['PA','AC']:
        all_mask=eligible & d.condition.eq(condition).to_numpy()
        pos_mask=all_mask & d.CD68_RNA_positive.to_numpy()
        total_n=int(all_mask.sum());pos_n=int(pos_mask.sum())
        for gene in GENES:
            numerator=int(d.loc[pos_mask,gene+'_UMI'].sum())
            n_detected=int((d.loc[pos_mask,gene+'_UMI']>0).sum())
            contribution=1000.*numerator/total_n
            mean_positive=1000.*numerator/pos_n
            rows.append(dict(condition=condition,gene=gene,n_all_cells=total_n,n_CD68_RNA_positive=pos_n,cytokine_UMI_in_CD68_positive=numerator,n_CD68_positive_cells_detecting_cytokine=n_detected,UMI_from_CD68_positive_per_1000_total_cells=contribution,UMI_per_1000_CD68_positive_cells=mean_positive))
    result=pd.DataFrame(rows)
    result.to_csv(O/'CD68_cytokine_summary.csv',index=False,float_format='%.12g')

if __name__=='__main__':main()
