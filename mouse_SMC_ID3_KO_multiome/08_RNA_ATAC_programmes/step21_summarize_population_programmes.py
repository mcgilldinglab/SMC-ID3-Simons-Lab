"""Summarize RNA and TSS accessibility across SMC populations."""
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1];OUT=HERE/'results'
DATA=OUT/'source_data'
DATA.mkdir(parents=True,exist_ok=True)
RNA=ROOT/'mouse_SMC_ID3_KO_multiome/02_scvi_and_clustering/results/ID3_GEX_SMC_label_scvi_scanpy_07.h5ad'
MEMBER=ROOT/'input_data/mouse_SMC_ID3_KO_multiome/curated_metadata/four_program_gene_membership.csv'

CONDITIONS = ['G1','G2','G3','G4']
SAMPLES = ['B6','ID3','ApoE','ID3ApoE']
MAP = dict(zip(SAMPLES,CONDITIONS))
LABELS = ['C3 vascular / inflammatory','C6 matrix-remodeling','Shared remodeling','Shared contractile']
SCOPES = [['C3'],['C6'],['C3','C6'],['C3','C6']]
POPULATIONS = ['C3','C6','C3+C6','C3+C6']

def prepare():
    membership = pd.read_csv(MEMBER)
    genes = list(dict.fromkeys(membership.gene))
    bins = pd.read_csv(DATA/'individual_gene_TSS_10bp_coverage_CPM.csv')
    windows = pd.read_csv(DATA/'individual_gene_TSS_window_mean_CPM.csv')

    a=ad.read_h5ad(RNA,backed='r')
    ids=a.raw.var_names.get_indexer(genes)
    if (ids < 0).any():
        raise KeyError(f"Missing programme genes: {np.asarray(genes)[ids < 0].tolist()}")
    order=np.argsort(ids)
    y=a.raw.X[:,ids[order]]
    x=(y.toarray() if hasattr(y,'toarray') else np.asarray(y)).astype(np.float64)[:,np.argsort(order)]
    obs=a.obs[['leiden','sample']].copy()
    obs['condition']=obs['sample'].astype(str).map(MAP)
    obs['cluster']='C'+obs.leiden.astype(str)
    a.file.close()
    meta=pd.read_csv(DATA/'exact_ATAC_subset_barcodes_and_RNA_labels.csv')
    meta=meta[meta.cluster.isin(['C3','C6'])].copy()
    obs['ATAC_matched']=obs.index.isin(meta.RNA_cellID)
    counts=[]
    for p,scope in enumerate(SCOPES,1):
        for sample,cond in zip(SAMPLES,CONDITIONS):
            mask=obs.cluster.isin(scope)&(obs['sample']==sample)
            n_all=int(mask.sum());n_matched=int((mask&obs.ATAC_matched).sum())
            counts.append(dict(program_number=p,cell_population=POPULATIONS[p-1],condition=cond,sample=sample,
                               n_all_RNA=n_all,n_ATAC=n_matched,n_matched_RNA=n_matched))
    pd.DataFrame(counts).to_csv(DATA/'program_population_condition_cell_counts.csv',index=False)

    summaries,profiles,contributions=[] ,[],[]
    for p in range(1,5):
        gs=membership.loc[membership.program_number==p,'gene'].tolist()
        target=x[:,[genes.index(g) for g in gs]].mean(axis=1)
        for condition,sample in zip(CONDITIONS,SAMPLES):
            d=bins[bins.gene.isin(gs)&(bins.condition==condition)&(bins.cluster==POPULATIONS[p-1])]
            mat=d.pivot(index='gene',columns='relative_bin_center',values='mean_CPM').loc[gs].sort_index(axis=1)
            profile=mat.mean(axis=0)
            win=windows[windows.gene.isin(gs)&(windows.condition==condition)&(windows.cluster==POPULATIONS[p-1])].set_index('gene').loc[gs]
            mean_atac=float(win.mean_CPM.mean())
            for offset,value in profile.items():
                profiles.append(dict(program_number=p,program=LABELS[p-1],cluster=POPULATIONS[p-1],condition=condition,sample=sample,
                                     n_genes=5,relative_bin_center=offset,mean_CPM=float(value)))
            mask=obs.cluster.isin(SCOPES[p-1])&(obs['sample']==sample)
            matched=mask&obs.ATAC_matched
            allmean=float(target[mask].mean()); matchmean=float(target[matched].mean())
            summaries.append(dict(program_number=p,program=LABELS[p-1],genes=';'.join(gs),cluster=POPULATIONS[p-1],condition=condition,sample=sample,
                                  n_genes=5,n_all_RNA_cells=int(mask.sum()),n_matched_RNA_cells=int(matched.sum()),n_ATAC_cells=int(matched.sum()),
                                  all_RNA_mean=allmean,matched_RNA_mean=matchmean,ATAC_mean_CPM=mean_atac,
                                  window_upstream_bp=2000,window_downstream_bp=2000,bin_width_bp=10,
                                  n_C3_RNA=int((mask&(obs.cluster=='C3')).sum()),n_C6_RNA=int((mask&(obs.cluster=='C6')).sum()),
                                  n_C3_ATAC=int((matched&(obs.cluster=='C3')).sum()),n_C6_ATAC=int((matched&(obs.cluster=='C6')).sum()),
                                  aggregation='RNA: equal individual cells and genes; ATAC: fragment-pooled CPM, equal loci and bases'))
            for gene in gs:
                gindex=genes.index(gene)
                raw=float(x[mask,gindex].mean());matchedraw=float(x[matched,gindex].mean());atac=float(win.loc[gene,'mean_CPM'])
                contributions.append(dict(program_number=p,program=LABELS[p-1],cluster=POPULATIONS[p-1],gene=gene,condition=condition,
                                          all_RNA_gene_mean=raw,matched_RNA_gene_mean=matchedraw,ATAC_gene_window_mean_CPM=atac,
                                          contribution_to_all_RNA_panel_mean=raw/5,contribution_to_matched_RNA_panel_mean=matchedraw/5,
                                          contribution_to_ATAC_panel_mean=atac/5,
                                          fraction_of_ATAC_panel_signal=atac/(5*mean_atac) if mean_atac>0 else np.nan))
    summary=pd.DataFrame(summaries);profile=pd.DataFrame(profiles)
    summary.to_csv(DATA/'four_programs_population_specific_RNA_ATAC_summary.csv',index=False)
    profile.to_csv(DATA/'four_programs_population_specific_TSS_mean_profiles_CPM.csv',index=False)
    pd.DataFrame(contributions).to_csv(DATA/'individual_gene_contributions_to_program_means.csv',index=False)

if __name__=='__main__':prepare()
