"""Compute the mouse multiome RNA UMAP before batch correction for Fig. S15D."""
from pathlib import Path

import pandas as pd
import scanpy as sc

RESULTS = Path(__file__).resolve().parent / "results"


def main():
    cells = sc.read_h5ad(RESULTS / "SMC_counts.h5ad")
    sc.pp.filter_genes(cells, min_cells=3)
    sc.pp.normalize_total(cells)
    sc.pp.log1p(cells)
    sc.pp.highly_variable_genes(cells, n_top_genes=2000)
    cells = cells[:, cells.var.highly_variable].copy()

    sc.tl.pca(cells, svd_solver="arpack")
    sc.pp.neighbors(cells, n_neighbors=10, n_pcs=40)
    sc.tl.umap(cells)

    coordinates = pd.DataFrame(cells.obsm["X_umap"], index=cells.obs_names,
                               columns=["UMAP1", "UMAP2"])
    coordinates["condition"] = cells.obs["sample"]
    coordinates.to_csv(RESULTS / "uncorrected_coordinates.csv.gz", index_label="cell_id")


if __name__ == "__main__":
    main()
