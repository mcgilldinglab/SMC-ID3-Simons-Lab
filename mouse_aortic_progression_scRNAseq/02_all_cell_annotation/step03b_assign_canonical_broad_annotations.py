#!/usr/bin/env python3
"""Annotate broad aortic clusters by canonical marker expression."""
from pathlib import Path
import anndata as ad
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
def main():
 out=HERE/'results';a=ad.read_h5ad(out/'Ascending_all_cells_RAW_CLUSTERS.h5ad')
 raw=a.obs.get('raw_scCobra_cluster',a.obs.scCobra_cluster).astype(str)
 a.obs['raw_scCobra_cluster']=raw
 definitions={'Fibroblasts':('Pdgfra','A1'),'Macrophages':('C1qa','A3'),
              'Chondrogenic stromal cells':('Acan','A7'),'T cells':('Cd3d','A8'),
              'Neutrophils':('S100a8','A9'),'Dendritic cells':('Flt3','A10')}
 genes=[g for g,_ in definitions.values()]
 x=a[:,genes].X;x=x.toarray() if hasattr(x,'toarray') else np.asarray(x)
 means=pd.DataFrame(x,index=a.obs_names,columns=genes).groupby(raw,observed=True).mean()
 counts=raw.value_counts();assigned={};types={}
 for lineage,(gene,stable) in definitions.items():
  ranked=means[gene].sort_values(ascending=False);winner=str(ranked.index[0])
  ratio=float(ranked.iloc[0]/max(float(ranked.iloc[1]),1e-12))
  if winner in assigned or ranked.iloc[0]<=0 or ratio<1.5:
    raise ValueError("Ambiguous canonical marker assignment for " + lineage)
  assigned[winner]=stable;types[winner]=lineage
 remaining=[str(c) for c in counts.index if str(c) not in assigned]
 for raw_id,stable in zip(sorted(remaining,key=lambda c:(-int(counts[c]),int(c))),['A0','A2','A4','A5','A6']):
  assigned[raw_id]=stable;types[raw_id]='SMC'
 a.obs['main_Leiden']=raw.map(assigned)
 a.obs['integrated_state']='ASC_'+a.obs.main_Leiden.astype(str)
 a.obs['cluster_cell_type']=raw.map(types)
 a.write_h5ad(out/'Ascending_all_cells_FINAL.h5ad',compression='gzip')
 a.obs.to_csv(out/'main_cell_metadata.csv.gz',index_label='cell_id')
if __name__=='__main__':main()
