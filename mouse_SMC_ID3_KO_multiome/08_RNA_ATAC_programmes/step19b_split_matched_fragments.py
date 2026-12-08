"""Export the C3/C6 fragment subsets used by 8A from the complete fragment input."""
from pathlib import Path
import gzip
import pandas as pd
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
def main():
    out=HERE/'results';frag=out/'fragments';data=out/'source_data'
    frag.mkdir(parents=True,exist_ok=True);data.mkdir(exist_ok=True)
    obs=pd.read_csv(HERE.parent/'07_rna_atac_matching/results/RNA_cells_with_ATAC_matching.csv.gz',index_col=0,dtype={'leiden':str})
    obs=obs.loc[obs.RNA_ATAC_matched&obs.leiden.isin(['3','6'])].copy()
    obs['RNA_cellID']=obs.index;obs['cluster']='C'+obs.leiden
    obs[['RNA_cellID','cluster','sample']].to_csv(data/'exact_ATAC_subset_barcodes_and_RNA_labels.csv',index=False)
    groups={barcode:(row['cluster'].lower(),row['sample']) for barcode,row in obs.iterrows()}
    files={(cluster,sample):gzip.open(frag/(cluster+'_'+sample+'.fragments.tsv.gz'),'wt') for cluster in ['c3','c6'] for sample in ['B6','ID3','ApoE','ID3ApoE']}
    counts={k:0 for k in files}
    try:
        with gzip.open(ROOT/'input_data/mouse_SMC_ID3_KO_multiome/source_inputs/ATAC/atac_fragments.tsv.gz','rt') as f:
            for line in f:
                if not line.strip() or line.startswith('#'):continue
                cols=line.rstrip('\n').split('\t')
                key=groups.get(cols[3])
                if key in files:files[key].write(line);counts[key]+=1
    finally:
        for f in files.values():f.close()
    pd.DataFrame([dict(cluster=c,sample=s,fragment_records=n) for (c,s),n in counts.items()]).to_csv(data/'fragment_subset_record_counts.csv',index=False)
if __name__=='__main__':main()
