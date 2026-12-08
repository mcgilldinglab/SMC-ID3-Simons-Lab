"""Select reporter-labelled cells and apply the registered per-sample RNA QC."""
from pathlib import Path
import argparse,re
import scanpy as sc
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
DS=ROOT/'mouse_SMC_ID3_KO_multiome'
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--raw-output',action='store_true');args=ap.parse_args()
    out=HERE/'results';out.mkdir(parents=True,exist_ok=True)
    src=ROOT/'input_data/mouse_SMC_ID3_KO_multiome/source_inputs'
    if args.raw_output:
        d=DS/'00_raw_to_counts/results'
        allcells=sc.read_10x_h5(d/'ID3_06M_arc_aggr/outs/filtered_feature_bc_matrix.h5',gex_only=True)
    else:allcells=sc.read_h5ad(src/'ID306M_GEX.h5ad')
    allcells.var_names_make_unique()
    keep=[];labels={};rows=[]
    specs=[('B6','1',5000,20),('ID3','2',4000,5),('ApoE','3',6000,5),('ID3ApoE','4',4000,15)]
    for sample,gem,genes,mt in specs:
        rp=(DS/'00_raw_to_counts/results/raw_counts'/sample/(sample+'_arc_mod')/'outs/filtered_feature_bc_matrix.h5') if args.raw_output else src/'reporter_matrices'/(sample+'_filtered_feature_bc_matrix.h5')
        reporter=sc.read_10x_h5(rp,gex_only=True);reporter.var_names_make_unique()
        eg=np.asarray(reporter[:,['eGFP']].X.toarray()).ravel()
        td=np.asarray(reporter[:,['tdTomato']].X.toarray()).ravel()
        calls=pd.Series(np.where((eg>0)&(td==0),'eGFP',np.where((td>0)&(eg==0),'tdTomato','Unknown')),index=reporter.obs_names)
        calls.index=[re.sub(r'-\d+$','-'+gem,b) for b in calls.index]
        ids=allcells.obs_names[allcells.obs_names.str.endswith('-'+gem)]
        a=allcells[ids].copy();a.obs['SMC']=calls.reindex(ids).fillna('Unknown')
        a=a[a.obs.SMC.isin(['eGFP','tdTomato'])].copy()
        a.var['mt']=a.var_names.str.startswith('mt-')
        sc.pp.calculate_qc_metrics(a,qc_vars=['mt'],percent_top=None,log1p=False,inplace=True)
        before=a.obs.copy();before['sample']=sample;before['condition']=sample;before['aggregate_cell_id']=before.index
        before.to_csv(out/(sample+'_preQC_metrics.csv.gz'),index_label='cell_id')
        sc.pp.filter_cells(a,min_genes=200);sc.pp.filter_genes(a,min_cells=3)
        a.var['mt']=a.var_names.str.startswith('mt-')
        sc.pp.calculate_qc_metrics(a,qc_vars=['mt'],percent_top=None,log1p=False,inplace=True)
        qc=(a.obs.n_genes_by_counts<genes)&(a.obs.pct_counts_mt<mt)
        decisions=a.obs.copy();decisions['retained_by_RNA_QC']=qc;decisions['sample']=sample
        decisions.to_csv(out/(sample+'_QC_decisions.csv.gz'),index_label='cell_id')
        a=a[qc].copy()
        final=a.obs_names[a.obs.SMC.eq('eGFP')]
        keep.extend(final.tolist())
        labels.update({b:sample for b in final})
        rows.append(dict(sample=sample,all_called_cells=len(ids),reporter_selected=len(before),RNA_QC_pass=a.n_obs,eGFP_final=len(final)))
    # The combined RNA model uses the original aggregate gene universe, as in the source assembly.
    b=allcells[allcells.obs_names.isin(keep)].copy()
    b.obs['SMC']='eGFP';b.obs['sample']=pd.Categorical(b.obs_names.map(labels),categories=sorted(x[0] for x in specs))
    b.write_h5ad(out/'SMC_counts.h5ad',compression='gzip')
    pd.DataFrame(rows).to_csv(out/'reporter_QC_retention.csv',index=False)
if __name__=='__main__':main()
