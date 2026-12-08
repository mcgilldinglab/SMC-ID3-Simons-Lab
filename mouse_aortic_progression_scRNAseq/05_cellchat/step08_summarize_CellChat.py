#!/usr/bin/env python3
"""Summarize cytokine signaling with pooled BH adjustment."""
from pathlib import Path
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
OUT=HERE/'results/summaries'
SENDERS=['A1','A3','A7','A8','A9','A10']
S=[f'S{i}' for i in range(9)]
PAIRS=['TNF_TNFRSF1A','TNF_TNFRSF1B','IL1B_IL1R1_IL1RAP']
def adjust_bh(p):
    order=np.argsort(p)
    adjusted=p[order]*len(p)/np.arange(1,len(p)+1)
    restored=np.empty_like(p)
    restored[order]=np.minimum.accumulate(adjusted[::-1])[::-1].clip(0,1)
    return restored
def write(d,name,index=False):
    d.to_csv(OUT/name,sep='\t',index=index,na_rep='NA')
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    grid=pd.MultiIndex.from_product([SENDERS,S,PAIRS],names=['source','target','interaction'])
    parts=[]
    for condition,sid in [('0M','103'),('4M','105')]:
        meta=pd.read_csv(HERE/'results/inputs'/sid/'metadata.tsv',sep='\t')
        sizes=meta.cellchat_label.value_counts()
        raw=pd.read_csv(HERE/'results/tables'/(sid+'_focus_triMean_ALL_EDGES.tsv.gz'),sep='\t')
        d=raw.set_index(grid.names).reindex(grid)[['score','p_native','eligible']].reset_index()
        d['n_source']=d.source.map(sizes);d['n_target']=d.target.map(sizes)
        eligible=d.n_source.gt(10)&d.n_target.gt(10)
        d['eligible']=eligible
        d.loc[~eligible,['score','p_native']]=np.nan
        d.insert(0,'condition',condition);d.insert(0,'sample',int(sid))
        # Native 1000-permutation P values receive the original plus-one correction.
        d['p_mc']=(np.round(d.p_native*1000)+1)/1001
        parts.append(d)
    tests=pd.concat(parts,ignore_index=True);eligible=tests.eligible
    # One BH family pools all actually eligible tests across BOTH conditions, as in the source rule.
    tests.loc[eligible,'q_bh']=adjust_bh(tests.loc[eligible,'p_mc'].to_numpy())
    tests['bh_supported']=eligible&tests.score.gt(0)&tests.q_bh.lt(.05)
    tests['retained_score']=tests.score.where(tests.bh_supported,0).where(eligible)
    write(tests,'TNF_IL1_ALL_A_TO_S_TRIMEAN_TESTS.tsv')
    routes=tests.groupby(['condition','source','target']).retained_score.sum(min_count=1).unstack('condition')
    write(routes,'TNF_IL1_ROUTE_TOTALS.tsv',True)
    scores=tests.pivot(index=['source','target','interaction'],columns='condition',values='retained_score')
    paired=scores.notna().all(axis=1);observed=scores.notna().any(axis=1)
    changes=pd.DataFrame({
        'shared_0M':scores['0M'].where(paired),'shared_4M':scores['4M'].where(paired),
        'shared_delta':(scores['4M']-scores['0M']).where(paired),
        'only_4M_score':scores['4M'].where(scores['0M'].isna()),
        'only_0M_score':scores['0M'].where(scores['4M'].isna()),
        'display_delta':(scores['4M'].fillna(0)-scores['0M'].fillna(0)).where(observed)})
    summary=changes.groupby('target').sum(min_count=1).reindex(S)
    summary['shared_rank']=summary.shared_delta.rank(ascending=False,method='min')
    summary['display_rank']=summary.display_delta.rank(ascending=False,method='min')
    write(summary,'TNF_IL1_INCOMING_DELTA_BY_SMC.tsv',True)
    write(changes.groupby(['target','interaction']).sum(min_count=1),'TNF_IL1_PAIR_DELTA_BY_SMC.tsv',True)
    print('Final CellChat tests and network summaries:',OUT)
if __name__=='__main__':main()
