from pathlib import Path
import scanpy as sc
def main():
    root=Path(__file__).resolve().parents[2]
    dataset='mouse_lineage_traced_SMC_scRNAseq_GSE141031'
    out=Path(__file__).resolve().parent/'results'
    out.mkdir(parents=True,exist_ok=True)
    a=sc.read_h5ad(root/dataset/'02_sccobra_and_smc_states/results/SMC_scCobra.h5ad')
    genes=['Myh11', 'Myl9', 'Cnn1', 'Acta2', 'Ppp1r14a']
    params=dict(ctrl_size=50,n_bins=25,random_state=0,ctrl_as_ref=True,use_raw=False)
    sc.tl.score_genes(a,gene_list=genes,gene_pool=a.var_names.tolist(),score_name='contractile',**params)
    a.obs[['SMC_subcluster','contractile']].to_csv(out/'contractile_scores_per_cell.csv')
    a.obs.groupby('SMC_subcluster',observed=True).contractile.mean().sort_values().to_csv(out/'contractile_scores_low_to_high.csv')
if __name__=='__main__':
    main()
