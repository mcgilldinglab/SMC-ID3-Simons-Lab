"""Apply the final 103/105 RNA QC directly to called-cell count tables."""
from pathlib import Path
import argparse
import scanpy as sc
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--raw-output',action='store_true');args=ap.parse_args()
    out=HERE/'results';out.mkdir(parents=True,exist_ok=True);rows=[]
    for sid,month,upper,mt in [('103','0M',4000,30),('105','4M',5000,10)]:
        src=ROOT/'input_data/mouse_aortic_progression_scRNAseq/source_inputs'/(sid+'_filtered_feature_bc_matrix.h5')
        if args.raw_output:src=HERE.parent/'00_raw_to_counts/results'/('Yale_'+sid+'_Ascending_'+month+'_HFD')/'outs/filtered_feature_bc_matrix.h5'
        a=sc.read_10x_h5(src,gex_only=True);a.var_names_make_unique()
        a.var['gene_symbol_original']=a.var_names
        a.obs['barcode']=a.obs_names;a.obs_names=[sid+'_'+b for b in a.obs_names]
        a.obs['sample']=sid;a.obs['condition']=month;a.layers['counts']=a.X.copy()
        initial=a.n_obs
        a.var['mt']=a.var.gene_symbol_original.astype(str).str.startswith('mt-')
        sc.pp.calculate_qc_metrics(a,qc_vars=['mt'],percent_top=None,log1p=False,inplace=True)
        before=a.obs[['sample','condition','n_genes_by_counts','total_counts','pct_counts_mt']].copy()
        before=before.rename(columns={k:'original_'+k for k in ['n_genes_by_counts','total_counts','pct_counts_mt']})
        sc.pp.filter_cells(a,min_genes=200)
        sc.pp.filter_genes(a,min_cells=3)
        a.var['mt']=a.var.gene_symbol_original.astype(str).str.startswith('mt-')
        sc.pp.calculate_qc_metrics(a,qc_vars=['mt'],percent_top=None,log1p=False,inplace=True)
        choose=(a.obs.n_genes_by_counts<upper)&(a.obs.pct_counts_mt<mt)
        a.obs['retained_by_RNA_QC']=choose
        before['retained_in_final_object']=before.index.isin(a.obs_names[choose])
        decisions=before.join(a.obs.drop(columns=['sample','condition']),how='left')
        decisions.to_csv(out/(sid+'_QC_decisions.csv.gz'),index_label='cell_id')
        a=a[choose].copy()
        a.write_h5ad(out/(sid+'_QC_counts.h5ad'),compression='gzip')
        rows.append(dict(sample=sid,initial=initial,retained=a.n_obs,genes=a.n_vars))
    pd.DataFrame(rows).to_csv(out/'QC_retention.csv',index=False)
if __name__=='__main__':main()
