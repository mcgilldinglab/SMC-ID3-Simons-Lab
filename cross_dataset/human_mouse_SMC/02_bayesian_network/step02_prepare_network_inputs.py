"""Export fresh 63-gene inputs for native Bayesian network training."""
from pathlib import Path
import json
import anndata as ad
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
def main():
    sets=HERE.parent/'01_ortholog_intersection/results'
    down=pd.read_csv(sets/'down_23.csv').HUMAN_GENE_SYM.tolist()
    up=pd.read_csv(sets/'up_40.csv').HUMAN_GENE_SYM.tolist()
    human=sorted(down+up)
    orth=pd.read_csv(ROOT/'input_data/reference/reference/ortholog_pairs.tsv',sep='\t').set_index('HUMAN_GENE_SYM')
    mouse=orth.loc[human,'MOUSE_GENE_SYM'].tolist()
    pairs=pd.DataFrame({'HUMAN_GENE_SYM':human,'MOUSE_GENE_SYM':mouse})
    for ds,folder,genes in [('GSE159677','human_carotid_plaque_scRNAseq_GSE159677',human),('GSE141031','mouse_lineage_traced_SMC_scRNAseq_GSE141031',mouse)]:
        source=ROOT/folder/'02_sccobra_and_smc_states/results/SMC_scCobra.h5ad'
        a=ad.read_h5ad(source)
        x=a[:,genes].X
        x=x.toarray() if hasattr(x,'toarray') else np.asarray(x)
        out=HERE/'results'/ds
        for d in ['inputs','results/observed','results/permutation','tables','logs']:(out/d).mkdir(parents=True,exist_ok=True)
        pd.DataFrame(x,index=a.obs_names,columns=genes).to_csv(out/'inputs/expression.csv.gz',index_label='cell_id')
        pd.DataFrame({'cell_id':a.obs_names}).to_csv(out/'inputs/cells.csv',index=False)
        pd.DataFrame({'gene':genes}).to_csv(out/'inputs/genes.csv',index=False)
        cfg=dict(dataset=ds, genes=genes, n_starts=100, n_permutations=10000,
                 seed_base=20261027, permutation_seed_offset=1000000)
        (out/'inputs/config.json').write_text(json.dumps(cfg,indent=2)+'\n')
    pairs.to_csv(HERE/'results/gene_pairs.csv',index=False)
if __name__=='__main__':main()
