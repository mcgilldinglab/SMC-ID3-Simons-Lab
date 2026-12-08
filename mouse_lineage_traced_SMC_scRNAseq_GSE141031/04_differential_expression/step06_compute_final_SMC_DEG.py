import re
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy import sparse
ROOT=Path(__file__).resolve().parent/'results'
DATASET='GSE141031'
TARGET='Id3' if DATASET=='GSE141031' else 'ID3'


def vec(x): return np.asarray(x).ravel()


def rank_table(t):
    t['direction']=np.where(t.log2FC>0,'up',np.where(t.log2FC<0,'down','zero'))
    metrics={'adjusted_p':(t.p_adjusted,True),'score_abs':(t.score.abs(),False),
             'log2FC_abs':(t.log2FC.abs(),False),'score_signed':(t.score,False),'log2FC_signed':(t.log2FC,False)}
    for name,(value,ascending) in metrics.items():
        for method in ['min','max']: t[f'rank_{name}_{method}']=value.rank(ascending=ascending,method=method).astype('Int64')
    for direction,idx in t.groupby('direction').groups.items():
        for name,(value,ascending) in list(metrics.items())[:3]:
            for method in ['min','max']:t.loc[idx,f'rank_{name}_within_direction_{method}']=value.loc[idx].rank(ascending=ascending,method=method)
    for fc,label in [(.6,'0p6')]:t[f'pass_q0p05_absFC{label}']=(t.p_adjusted<.05)&(t.log2FC.abs()>fc)
    return t


def compute(objects,tasks):
    id3=[];counts=[];tables={};markers=[]
    for scope,info,mt,mr in tasks:
        name=info['comparison'];a=objects[scope]
        if info['status'].startswith('NOT_TESTED'):
            id3.append(dict(**info,gene=TARGET)); continue
        dest=ROOT/'tables/DEG'/f'{name}_ALL_genes.csv.gz'
        b=a[mt|mr].copy();bt=mt[mt|mr];br=~bt
        keep=vec((b.layers['counts']>0).sum(0))>0
        pd.DataFrame(dict(gene=b.var_names,tested=keep,reason=np.where(keep,'detected','zero_in_both_groups'))).to_csv(ROOT/'tables/DEG'/f'{name}_gene_universe.csv.gz',index=False)
        b=b[:,keep].copy();b.obs['_comparison']=pd.Categorical(np.where(bt,'target','reference'))
        # Natural-log metadata may lose its None-valued base on AnnData 0.8 round trip.
        b.uns.setdefault('log1p', {}).setdefault('base', None)
        sc.tl.rank_genes_groups(b,groupby='_comparison',groups=['target'],reference='reference',method='wilcoxon',
             tie_correct=True,corr_method='benjamini-hochberg',use_raw=False,rankby_abs=False,n_genes=b.n_vars,pts=True)
        t=sc.get.rank_genes_groups_df(b,group='target').rename(columns={'names':'gene','scores':'score','logfoldchanges':'log2FC','pvals':'p_value','pvals_adj':'p_adjusted'})
        expression=pd.DataFrame(dict(gene=b.var_names,mean_log1p_target=vec(b.X[bt].mean(0)),mean_log1p_reference=vec(b.X[br].mean(0)),
                  pct_detected_target=100*vec((b.layers['counts'][bt]>0).mean(0)),pct_detected_reference=100*vec((b.layers['counts'][br]>0).mean(0))))
        t=rank_table(t.merge(expression,on='gene',validate='one_to_one'));t['n_tested_genes']=b.n_vars
        t.to_csv(dest,index=False)
        carrier=ad.AnnData(sparse.csr_matrix((0,0)));carrier.uns['rank_genes_groups']=b.uns['rank_genes_groups'];carrier.uns['comparison_metadata']=info
        carrier.write_h5ad(ROOT/'results'/f'{name}_native_rank_genes_groups.h5ad',compression='gzip')
        tables[name]=t
        hit=t.loc[t.gene.eq(TARGET)]
        id3.append(dict(**info,**hit.iloc[0].to_dict()) if len(hit) else dict(**info,gene=TARGET,gene_status='not_detected'))
        for fc,label in [(.6,'0p6')]:
            selected=t.loc[(t.p_adjusted<.05)&(t.log2FC.abs()>fc)]
            for direction in ['up','down']:
                st=selected.loc[selected.direction.eq(direction)]
                st.to_csv(ROOT/'tables/filtered'/f'{name}_{direction}_q0p05_FC{label}.csv.gz',index=False)
                counts.append(dict(**info,direction=direction,q_cutoff=.05,abs_log2FC_cutoff=fc,n_DEG=len(st),ID3_pass=TARGET in set(st.gene)))
        if info['family'].endswith('subcluster_vs_rest'):
            top=t.loc[(t.p_adjusted<.05)&(t.log2FC>0)].sort_values(['score','gene'],ascending=[False,True]).head(5)
            markers.extend(dict(scope=scope,cluster=info['population'],marker_order=i+1,**row) for i,row in enumerate(top.to_dict('records')))
    summary=pd.DataFrame(id3);summary.to_csv(ROOT/'tables/ID3_ALL_comparisons.csv',index=False)
    pd.DataFrame(counts).to_csv(ROOT/'tables/ALL_DEG_counts_by_cutoff_and_direction.csv',index=False)
    pd.DataFrame(markers).to_csv(ROOT/'tables/ALL_top5_positive_markers.csv',index=False)
    return summary,tables,pd.DataFrame(markers)

def main():
    package=Path(__file__).resolve().parents[2]
    ds_folder='mouse_lineage_traced_SMC_scRNAseq_GSE141031'
    a=ad.read_h5ad(package/ds_folder/'02_sccobra_and_smc_states/results/SMC_scCobra.h5ad')
    scope='all_SMC'
    objects={scope:a}
    tasks=[]
    def add(name,family,population,target,reference,mt,mr):
        mt=np.asarray(mt,bool);mr=np.asarray(mr,bool)
        info=dict(dataset=DATASET,scope=scope,comparison=name,family=family,population=population,
                  target=target,reference=reference,n_target=int(mt.sum()),n_reference=int(mr.sum()),
                  status='TESTED')
        tasks.append((scope,info,mt,mr))
    cats=sorted(set(a.obs.SMC_subcluster.astype(str)),key=lambda x:int(re.findall(r'\d+',x)[-1]))
    for c in cats:
        mask=a.obs.SMC_subcluster.astype(str).eq(c).to_numpy()
        add(c+'_vs_other_SMC','subcluster_vs_rest',c,c,'other_SMC',mask,~mask)
    cond=a.obs.condition.astype(str)
    if DATASET=='GSE159677':
        add('all_SMC_AC_vs_PA','pooled_AC_vs_PA','all_SMC','AC','PA',cond.eq('AC'),cond.eq('PA'))
    else:
        add('all_SMC_4M_vs_0_1_2M','pooled_time_comparison','all_SMC','4m','0m_1m_2m',
            cond.eq('4m'),cond.isin(['0m','1m','2m']))
    for folder in ['tables/DEG','tables/filtered','results']:
        (ROOT/folder).mkdir(parents=True,exist_ok=True)
    compute(objects,tasks)
if __name__=='__main__':
    main()
