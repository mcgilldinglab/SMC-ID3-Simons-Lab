from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[3]
OUT=Path(__file__).resolve().parent/'results'
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    mapping=pd.read_csv(ROOT/'input_data/reference/reference/ortholog_pairs.tsv',sep='\t').drop_duplicates()
    inputs={
      'human_SC11':ROOT/'human_carotid_plaque_scRNAseq_GSE159677/04_differential_expression/results/tables/DEG/SC11_vs_other_SMC_ALL_genes.csv.gz',
      'human_AC_PA':ROOT/'human_carotid_plaque_scRNAseq_GSE159677/04_differential_expression/results/tables/DEG/all_SMC_AC_vs_PA_ALL_genes.csv.gz',
      'mouse_SC6':ROOT/'mouse_lineage_traced_SMC_scRNAseq_GSE141031/04_differential_expression/results/tables/DEG/SC6_vs_other_SMC_ALL_genes.csv.gz',
      'mouse_4M':ROOT/'mouse_lineage_traced_SMC_scRNAseq_GSE141031/04_differential_expression/results/tables/DEG/all_SMC_4M_vs_0_1_2M_ALL_genes.csv.gz'}
    names=list(inputs)
    sets={'up':{},'down':{}}
    for name,path in inputs.items():
        table=pd.read_csv(path)
        symbol='HUMAN_GENE_SYM' if name.startswith('human') else 'MOUSE_GENE_SYM'
        for direction in ['up','down']:
            sign=table.log2FC>.6 if direction=='up' else table.log2FC<-.6
            genes=set(table.loc[(table.p_adjusted<.05)&sign,'gene'])
            sets[direction][name]=set(mapping.loc[mapping[symbol].isin(genes),'HUMAN_GENE_SYM'])
    down=set.intersection(*sets['down'].values())
    up=set.intersection(*sets['up'].values())
    rows=[]
    for direction in ['up','down']:
        universe=set.union(*sets[direction].values())
        for mask in range(1,16):
            genes={g for g in universe if sum((g in sets[direction][name])<<i for i,name in enumerate(names))==mask}
            rows.append(dict(direction=direction,membership_bits=format(mask,'04b'),mask=mask,n_genes=len(genes),genes=';'.join(sorted(genes))))
    pd.DataFrame(rows).to_csv(OUT/'VENN_four_set_exclusive_regions.csv',index=False)
    pd.DataFrame({'HUMAN_GENE_SYM':sorted(down),'direction':'down'}).to_csv(OUT/'down_23.csv',index=False)
    pd.DataFrame({'HUMAN_GENE_SYM':sorted(up),'direction':'up'}).to_csv(OUT/'up_40.csv',index=False)
if __name__=='__main__':
    main()
