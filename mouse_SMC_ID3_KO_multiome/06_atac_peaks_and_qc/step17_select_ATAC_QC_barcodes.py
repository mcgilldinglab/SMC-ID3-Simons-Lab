"""Select ATAC barcodes with the original native automatic Otsu thresholds."""
from pathlib import Path
import json
from pycisTopic.qc import get_barcodes_passing_qc_for_sample
HERE=Path(__file__).resolve().parent
def main():
    out=HERE/'results/qc'
    barcodes,thresholds=get_barcodes_passing_qc_for_sample(sample_id='ID3',pycistopic_qc_output_dir=str(out),
        unique_fragments_threshold=None,tss_enrichment_threshold=None,frip_threshold=0,use_automatic_thresholds=True)
    (out/'ID3.cbs_for_otsu_thresholds.tsv').write_text('\n'.join(map(str,barcodes))+'\n')
    (out/'automatic_thresholds.json').write_text(json.dumps(thresholds,indent=2,default=str)+'\n')
if __name__=='__main__':main()
