import os
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
INPUT=ROOT/'input_data/mouse_SMC_ID3_KO_multiome'
OUT=HERE/'results'
OUT.mkdir(parents=True,exist_ok=True)
# Ray UNIX sockets require a short path; it still remains inside the repository.
TMP=Path(os.environ.get('ID3_RAY_TMP_ROOT',str(ROOT/'.r')));TMP.mkdir(parents=True,exist_ok=True)

import pycisTopic
pycisTopic.__version__

import os
out_dir = str(OUT)
os.makedirs(out_dir, exist_ok = True)

fragments_dict = {
    "ID3": str(INPUT/'source_inputs/ATAC/atac_fragments.tsv.gz')
}

## create a cell metadata file
import scanpy as sc
adata_gex = sc.read_h5ad(ROOT/'mouse_SMC_ID3_KO_multiome/02_scvi_and_clustering/results/ID3_GEX_SMC_label_scvi_scanpy_07.h5ad')

import pandas as pd

cell_data = adata_gex.obs
cell_data["Sample_id"] = "ID3"
cell_data

chromsizes = pd.read_table(
    INPUT/'reference/mm10.chrom.sizes',
    header = None,
    names = ["Chromosome", "End"]
)
chromsizes.insert(1, "Start", 0)
chromsizes.head()

from pycisTopic.pseudobulk_peak_calling import export_pseudobulk
os.makedirs(os.path.join(out_dir, "consensus_peak_calling"), exist_ok = True)
os.makedirs(os.path.join(out_dir, "consensus_peak_calling/pseudobulk_bed_files"), exist_ok = True)
os.makedirs(os.path.join(out_dir, "consensus_peak_calling/pseudobulk_bw_files"), exist_ok = True)


bw_paths, bed_paths = export_pseudobulk(
    input_data = cell_data,
    variable = "leiden",
    sample_id_col = "Sample_id",
    chromsizes = chromsizes,
    bed_path = os.path.join(out_dir, "consensus_peak_calling/pseudobulk_bed_files"),
    bigwig_path = os.path.join(out_dir, "consensus_peak_calling/pseudobulk_bw_files"),
    path_to_fragments = fragments_dict,
    n_cpu = 16,
    normalize_bigwig = True,
    temp_dir = str(TMP),
    split_pattern = "-"
)

with open(os.path.join(out_dir, "consensus_peak_calling/bw_paths.tsv"), "wt") as f:
    for v in bw_paths:
        _ = f.write(f"{v}\t{bw_paths[v]}\n")

with open(os.path.join(out_dir, "consensus_peak_calling/bed_paths.tsv"), "wt") as f:
    for v in bed_paths:
        _ = f.write(f"{v}\t{bed_paths[v]}\n")

bw_paths = {}
with open(os.path.join(out_dir, "consensus_peak_calling/bw_paths.tsv")) as f:
    for line in f:
        v, p = line.strip().split("\t")
        bw_paths.update({v: p})

bed_paths = {}
with open(os.path.join(out_dir, "consensus_peak_calling/bed_paths.tsv")) as f:
    for line in f:
        v, p = line.strip().split("\t")
        bed_paths.update({v: p})

from pycisTopic.pseudobulk_peak_calling import peak_calling
macs_path = "macs2"

os.makedirs(os.path.join(out_dir, "consensus_peak_calling/MACS"), exist_ok = True)

narrow_peak_dict = peak_calling(
    macs_path = macs_path,
    bed_paths = bed_paths,
    outdir = os.path.join(os.path.join(out_dir, "consensus_peak_calling/MACS")),
    genome_size = 'mm',
    n_cpu = 10,
    input_format = 'BEDPE',
    shift = 73,
    ext_size = 146,
    keep_dup = 'all',
    q_value = 0.05,
    _temp_dir = str(TMP),
    _plasma_directory = str(TMP)
)

from pycisTopic.iterative_peak_calling import get_consensus_peaks
# Other param
peak_half_width=250
path_to_blacklist=str(INPUT/'reference/mm10-blacklist.v2.bed')
# Get consensus peaks
consensus_peaks = get_consensus_peaks(
    narrow_peaks_dict = narrow_peak_dict,
    peak_half_width = peak_half_width,
    chromsizes = chromsizes,
    path_to_blacklist = path_to_blacklist)

consensus_peaks.to_bed(
    path = os.path.join(out_dir, "consensus_peak_calling/consensus_regions.bed"),
    keep =True,
    compression = 'infer',
    chain = False)

