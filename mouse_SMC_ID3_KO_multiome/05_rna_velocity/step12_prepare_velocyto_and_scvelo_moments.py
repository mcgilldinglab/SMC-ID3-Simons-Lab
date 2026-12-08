from pathlib import Path
import os
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=HERE/'results';OUT.mkdir(parents=True,exist_ok=True)
os.chdir(OUT)
import loompy
import scanpy as sc
import scvelo as scv

adata_gex = sc.read_h5ad(ROOT/'mouse_SMC_ID3_KO_multiome/02_scvi_and_clustering/results/ID3_GEX_SMC_label_scvi_scanpy_07.h5ad')
dict_source = dict(zip(adata_gex.obs.index, adata_gex.obs["sample"]))
dict_leiden= dict(zip(adata_gex.obs.index, adata_gex.obs.leiden))

adata_orig = sc.read_h5ad(ROOT/'mouse_SMC_ID3_KO_multiome/01_reporter_selection_and_rna_qc/results/SMC_counts.h5ad')
dict_gene_id = dict(zip(adata_orig.var['gene_ids'], adata_orig.var.index))

loom_root=os.environ.get('ID3_LOOM_INPUT')
def loom_path(sample):
    if loom_root:return str(Path(loom_root)/sample/'velocyto'/(sample+'.loom'))
    return str(ROOT/'input_data/mouse_SMC_ID3_KO_multiome/velocity_inputs/loom'/(sample+'.loom'))
loom_files=[loom_path(sample) for sample in ['B6','ApoE','ID3','ID3ApoE']]

loompy.combine(loom_files, key='Accession', output_file='ID3.loom')

adata_loom = sc.read_loom('ID3.loom')

adata_loom.var_names_make_unique()

## modify cell id
def process_cell_id(cell_id):
    if 'B6' in cell_id:
        return cell_id.split(':')[1][:-1] + '-1'
    elif 'ID3ApoE' in cell_id:
        return cell_id.split(':')[1][:-1] + '-4'
    elif 'ApoE' in cell_id:
        return cell_id.split(':')[1][:-1] + '-3'
    elif 'ID3' in cell_id:
        return cell_id.split(':')[1][:-1] + '-2'
    
adata_loom.obs["cell_barcode"] = adata_loom.obs.index
adata_loom.obs['cell_barcode'] = adata_loom.obs['cell_barcode'].apply(process_cell_id)

adata_loom.obs['sample'] = adata_loom.obs['cell_barcode'].map(dict_source)
adata_loom.obs['leiden'] = adata_loom.obs['cell_barcode'].map(dict_leiden)
adata_loom.obs

adata_loom = adata_loom[~adata_loom.obs['leiden'].isna(), :]

adata_loom.var["gene_name"] = adata_loom.var["Accession"].map(dict_gene_id)
adata_loom.var = adata_loom.var.set_index('gene_name')
adata_loom.var.index.name = None

adata_loom.obs = adata_loom.obs.set_index("cell_barcode")
adata_loom.obs.index.name = None

# reorder scvi
adata_gex = adata_gex[adata_loom.obs.index]

# Copy X_umap to adata_loom.
adata_loom.obsm['X_umap'] = adata_gex.obsm['X_umap']

adata_loom.write("ID3_loom.h5ad")

scv.pp.filter_and_normalize(adata_loom, min_shared_counts=20, n_top_genes=2000)
scv.pp.moments(adata_loom, n_pcs=30, n_neighbors=30)

adata_loom.write("ID3_loom_scvclean.h5ad")
