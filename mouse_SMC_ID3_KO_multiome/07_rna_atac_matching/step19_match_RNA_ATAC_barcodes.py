from pathlib import Path
import anndata as ad
import pandas as pd
def main():
    root=Path(__file__).resolve().parents[2]
    out=Path(__file__).resolve().parent/'results';out.mkdir(parents=True,exist_ok=True)
    passed=set((root/'mouse_SMC_ID3_KO_multiome/06_atac_peaks_and_qc/results/qc/ID3.cbs_for_otsu_thresholds.tsv').read_text().splitlines())
    a=ad.read_h5ad(root/'mouse_SMC_ID3_KO_multiome/02_scvi_and_clustering/results/ID3_GEX_SMC_label_scvi_scanpy_07.h5ad',backed='r')
    rna=set(a.obs_names);matched=rna&passed
    obs=a.obs.copy();obs['RNA_ATAC_matched']=obs.index.isin(matched)
    obs.to_csv(out/'RNA_cells_with_ATAC_matching.csv.gz')
    pd.DataFrame({'ATAC_only_barcode':sorted(passed-rna)}).to_csv(out/'ATAC_only_barcodes.csv',index=False)
    a.file.close()
if __name__=='__main__':main()
