#!/usr/bin/env python3
"""Recompute native Wilcoxon tests and final C3/C6 gene lists from the new RNA atlas."""
# Native Scanpy defaults are retained: .raw expression, Wilcoxon, tie_correct=False and BH.
from pathlib import Path
import json
import scanpy as sc
import pandas as pd
HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
def main():
    d=OUT/'DEG_results';d.mkdir(parents=True,exist_ok=True)
    a=sc.read_h5ad(HERE.parent/'02_scvi_and_clustering/results/ID3_GEX_SMC_label_scvi_scanpy_07.h5ad')
    # AnnData 0.8 may omit a None-valued HDF5 attribute on round trip.
    # U01 uses natural-log log1p; restore its base metadata without changing expression.
    a.uns.setdefault('log1p', {}).setdefault('base', None)
    sc.tl.rank_genes_groups(a,'leiden',method='wilcoxon')
    result=a.uns['rank_genes_groups'];groups=result['names'].dtype.names
    table=pd.DataFrame({g+'_'+key:result[key][g] for g in groups for key in ['names','pvals','pvals_adj','logfoldchanges','scores']})
    table.to_csv(d/'ID3_DE_wilcoxon_07.csv',index=False)
    up={};counts={}
    for g in groups:
        for direction,sign in [('up',1),('down',-1)]:
            chosen=table.loc[(table[g+'_pvals_adj']<.05)&(sign*table[g+'_logfoldchanges']>.6),g+'_names']
            chosen.to_csv(d/('ID3_DE_wilcoxon_07_leidencluster_'+g+'_'+direction+'_'+str(len(chosen))+'.csv'),index=False,header=False)
            counts['C'+g+'_'+direction]=len(chosen)
            if direction=='up':up[g]=set(chosen.astype(str))
    for g in ['3','6']:
        pd.Series(sorted(up[g]),dtype=str).to_csv(d/('C'+g+'_up_genes.csv'),index=False,header=False)
        other=set().union(*(up[k] for k in groups if k!=g))
        specific=sorted(up[g]-other)
        pd.Series(specific,dtype=str).to_csv(d/('C'+g+'_specific_up_genes.csv'),index=False,header=False)
        counts['C'+g+'_specific_up']=len(specific)
    # Compute each set from this run's in-memory tests; never read stale output globs.
    (OUT/'DEG_gene_set_counts.json').write_text(json.dumps(counts,indent=2)+'\n')
    print(json.dumps(counts,indent=2))
if __name__=='__main__':main()
