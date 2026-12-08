"""Calculate the original strand-oriented TSS CPM profiles from newly selected fragments."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import csv,gzip
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=HERE/'results'
DATA=OUT/'source_data';BW=OUT/'fragments'
MEMBER=ROOT/'input_data/mouse_SMC_ID3_KO_multiome/curated_metadata/four_program_gene_membership.csv'
MODELS=ROOT/'input_data/mouse_SMC_ID3_KO_multiome/reference/mm10_selected_gene_models.csv'
CHROMS=ROOT/'input_data/mouse_SMC_ID3_KO_multiome/reference/mm10.chrom.sizes'
SAMPLES=['B6','ID3','ApoE','ID3ApoE'];CONDITIONS=['G1','G2','G3','G4']
def readcsv(path):
    with path.open() as f: return list(csv.DictReader(f))

def writecsv(path, rows):
    with path.open('w', newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)

def scan_fragments(job):
    cluster,sample,models,chromsizes = job
    path=BW/(cluster.lower()+'_'+sample+'.fragments.tsv.gz')
    by_chrom={}
    for i,m in enumerate(models):
        anchor=int(m['start0']) if m['strand']=='+' else int(m['end'])
        by_chrom.setdefault(m['chrom'],[]).append((i,anchor-2000,anchor+2000))
    changes=np.zeros((len(models),4001),dtype=np.int64)
    n=0; excluded=0; names=set()
    with gzip.open(str(path),'rt') as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'):continue
            chrom,start,end,name,*_=line.rstrip('\n').split('\t')
            if chrom not in chromsizes:excluded+=1;continue
            start=int(start);end=int(end)
            n+=1;names.add(name)
            for i,lo,hi in by_chrom.get(chrom,[]):
                if start<hi and end>lo:
                    changes[i,max(start,lo)-lo]+=1
                    changes[i,min(end,hi)-lo]-=1
    depth=changes[:,:-1].cumsum(axis=1)
    print('Fragments counted:',cluster,sample,n,'cells',len(names),flush=True)
    return cluster,sample,n,excluded,names,depth

def main():
    DATA.mkdir(parents=True,exist_ok=True)
    genes=list(dict.fromkeys(r['gene'] for r in readcsv(MEMBER)))
    lookup={r['gene']:r for r in readcsv(MODELS)};models=[lookup[g] for g in genes]
    with CHROMS.open() as f:chromsizes={r.split()[0]:int(r.split()[1]) for r in f if r.strip()}
    result={};denoms=[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for cluster,sample,n,excluded,names,depth in pool.map(scan_fragments,[(c,s,models,chromsizes) for c in ['C3','C6'] for s in SAMPLES]):
            result[cluster,sample]=(n,depth,names)
            denoms.append(dict(cluster=cluster,sample=sample,condition=CONDITIONS[SAMPLES.index(sample)],n_ATAC_cells=len(names),eligible_fragment_records=n,excluded_chromosome_records=excluded))
    rows=[];windows=[]
    for cluster in ['C3','C6','C3+C6']:
        for sample,condition in zip(SAMPLES,CONDITIONS):
            if cluster=='C3+C6':
                n3,d3,b3=result['C3',sample];n6,d6,b6=result['C6',sample]
                n=n3+n6;depth=d3+d6
                denoms.append(dict(cluster=cluster,sample=sample,condition=condition,n_ATAC_cells=len(b3|b6),eligible_fragment_records=n,excluded_chromosome_records=0))
            else:n,depth,_=result[cluster,sample]
            for i,m in enumerate(models):
                gene=m['gene'];anchor=int(m['start0']) if m['strand']=='+' else int(m['end']);lo,hi=anchor-2000,anchor+2000
                raw_cpm=depth[i].astype(float)*1e6/n
                if cluster!='C3+C6':
                    # Preserve the original native BigWig float32 storage precision.
                    values=raw_cpm.astype(np.float32).astype(np.float64)
                else:
                    values=raw_cpm
                oriented=values if m['strand']=='+' else values[::-1]
                binned=oriented.reshape(400,10).mean(1)
                for j,value in enumerate(binned):
                    start,end=(lo+j*10,lo+(j+1)*10) if m['strand']=='+' else (hi-(j+1)*10,hi-j*10)
                    rows.append(dict(gene=gene,cluster=cluster,sample=sample,condition=condition,chromosome=m['chrom'],strand=m['strand'],annotation_TSS_base0=int(m['tss']),BED_TSS_boundary=anchor,bin_genomic_start=start,bin_genomic_end=end,relative_bin_start=-2000+j*10,relative_bin_end=-2000+(j+1)*10,relative_bin_center=-1995+j*10,mean_CPM=float(value)))
                windows.append(dict(gene=gene,cluster=cluster,sample=sample,condition=condition,
                    chromosome=m['chrom'],strand=m['strand'],window_start=lo,window_end=hi,
                    window_length_bp=4000,eligible_fragment_records=n,mean_CPM=float(values.mean())))
    writecsv(DATA/'individual_gene_TSS_10bp_coverage_CPM.csv',rows)
    writecsv(DATA/'individual_gene_TSS_window_mean_CPM.csv',windows)
    writecsv(DATA/'ATAC_fragment_normalization_denominators.csv',denoms)
if __name__=='__main__':main()
