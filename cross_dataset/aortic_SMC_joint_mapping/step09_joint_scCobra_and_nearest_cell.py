#!/usr/bin/env python3
"""Fit a joint scCobra model and map Chen SC6 cells to their nearest ascending-aorta SMC."""
from pathlib import Path
import importlib
import anndata as ad
import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.neighbors import KNeighborsClassifier
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=HERE/'results'
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    r=ad.read_h5ad(ROOT/'mouse_aortic_progression_scRNAseq/03_smc_subclustering/results/Ascending_SMC_only_scCobra_Leiden.h5ad')
    q=ad.read_h5ad(ROOT/'mouse_lineage_traced_SMC_scRNAseq_GSE141031/02_sccobra_and_smc_states/results/SMC_scCobra.h5ad')
    raw=ad.read_h5ad(ROOT/'mouse_lineage_traced_SMC_scRNAseq_GSE141031/01_inputs_and_smc_selection/results/SMC_gene_ID_counts_log1p.h5ad')
    raw=raw[q.obs_names].copy()
    nref=r.n_obs
    lookup={str(g):i for i,g in enumerate(raw.var.ensembl_stable_id)}
    rows=[]
    for i,(gene,v) in enumerate(r.var.iterrows()):
        stable=str(v.gene_ids).split('.')[0]
        if stable in lookup:
            k=lookup[stable]
            rows.append(dict(reference_gene=gene,reference_gene_id=stable,reference_column=i,Chen_source_column=k,
                             Chen_source_feature_id=str(raw.var_names[k]),Chen_source_gene_symbol=str(raw.var.iloc[k].gene_symbol)))
    mapping=pd.DataFrame(rows)
    ri=mapping.reference_column.to_numpy(int);qi=mapping.Chen_source_column.to_numpy(int)
    rc=sparse.csr_matrix(r.layers['counts']);qc=sparse.csr_matrix(raw.layers['counts'])
    counts=sparse.vstack([rc[:,ri],qc[:,qi]],format='csr').astype(np.float32)
    den=np.concatenate([np.asarray(rc.sum(axis=1)).ravel(),q.obs.normalization_total_endogenous_UMI.to_numpy(float)])
    x=counts.multiply((10000./den)[:,None]).tocsr();x.data=np.log1p(x.data)
    pieces=[]
    for name,obj,labels in [('Yale_2018',r,r.obs.smc_only_cluster),('Chen_GSE141031',q,q.obs.SMC_subcluster)]:
        d=pd.DataFrame(index=('Yale::' if name=='Yale_2018' else 'Chen::')+obj.obs_names)
        d['original_cell_id']=obj.obs_names;d['dataset']=name
        d['sample']=obj.obs['sample' if name=='Yale_2018' else 'sample_id'].astype(str).to_numpy()
        d['condition']=obj.obs.condition.astype(str).to_numpy();d['fixed_cluster']=labels.astype(str).to_numpy()
        d['study_sample']=('Yale_' if name=='Yale_2018' else 'Chen_')+d['sample']
        d['month']=d['sample'].map({'103':0,'105':4}) if name=='Yale_2018' else obj.obs.month.to_numpy()
        pieces.append(d)
    obs=pd.concat(pieces);obs.index.name='joint_cell_id'
    obs['study_sample']=pd.Categorical(obs.study_sample,categories=sorted(obs.study_sample.unique()))
    var=mapping.set_index('reference_gene').drop(columns=['reference_column','Chen_source_column'])
    a=ad.AnnData(x,obs=obs,var=var,layers={'counts':counts})
    sc.pp.highly_variable_genes(a,flavor='seurat_v3',n_top_genes=2000,layer='counts',batch_key='study_sample',subset=False)
    hv=a.var.highly_variable.to_numpy()
    b=ad.AnnData(np.asarray(a[:,hv].X.toarray(),dtype=np.float32),obs=a.obs[['study_sample']].copy(),var=pd.DataFrame(index=a.var_names[hv]))
    import torch
    torch.set_num_threads(2);torch.set_num_interop_threads(2);sc.settings.n_jobs=2
    if not hasattr(np,'Inf'):np.Inf=np.inf
    f=importlib.import_module('scCobra.function')
    result=f.scCobra(b,batch_name='study_sample',processed=True,batch_size=64,lr=.0002,max_iteration=30000,
                    seed=124,gpu=0,outdir=str(OUT/'native_model'),ignore_umap=True,show=False,assess=False,num_workers=0,eval=False)
    if result is None:result=ad.read_h5ad(OUT/'native_model/adata.h5ad')
    z=np.asarray(result.obsm['latent'],dtype=np.float32)
    a.obsm['X_scCobra_joint']=z
    sc.pp.neighbors(a,n_neighbors=15,use_rep='X_scCobra_joint',random_state=20261009)
    sc.tl.umap(a,min_dist=.5,random_state=20261009)
    # Map Chen SC6 cells to their nearest ascending SMC in the joint latent.
    knn=KNeighborsClassifier().fit(z[:nref],a.obs.fixed_cluster.iloc[:nref])
    distances,indices=knn.kneighbors(z[nref:])
    pred=a.obs.iloc[nref:].copy()
    pred['neighbor_1_cluster']=a.obs.fixed_cluster.iloc[:nref].to_numpy()[indices[:,0]]
    pred['neighbor_1_cell_id']=a.obs.original_cell_id.iloc[:nref].to_numpy()[indices[:,0]]
    pred['neighbor_1_distance']=distances[:,0]
    pred.to_csv(OUT/'Chen_to_current_nearest_cell_assignments.tsv',sep='\t')
    counts_table=pd.DataFrame(index=pd.Index([f'S{i}' for i in range(9)],name='Yale_SMC_cluster'))
    sc6=pred.loc[pred.fixed_cluster.eq('SC6')]
    for scope,part in [('pooled',sc6),('Chen_4M',sc6.loc[sc6.month.eq(4)])]:
        counts_table[scope+'_nearest_1_count']=part.neighbor_1_cluster.value_counts().reindex(counts_table.index,fill_value=0)
        counts_table[scope+'_nearest_1_fraction']=counts_table[scope+'_nearest_1_count']/len(part)
    counts_table=counts_table.sort_values('pooled_nearest_1_count',ascending=False,kind='stable')
    counts_table.to_csv(OUT/'CHEN_SC6_JOINT_SCCOBRA_NEAREST1_COUNTS.tsv',sep='\t')
    mapping.to_csv(OUT/'JOINT_SHARED_GENE_ID_MAPPING.tsv',sep='\t',index=False)
    a.var.loc[hv].to_csv(OUT/'JOINT_TRAINING_2000_HVG.tsv',sep='\t',index_label='gene')
    a.write_h5ad(OUT/'Joint_scCobra_SMC_only_preserved_clusters.h5ad',compression='gzip')
if __name__=='__main__':main()
