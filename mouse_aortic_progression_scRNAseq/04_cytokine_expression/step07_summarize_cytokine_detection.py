"""Summarize cytokine expression and receptor co-detection in aortic scRNA-seq."""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


HERE = Path(__file__).resolve().parent
DATASET = HERE.parent
OUTPUT = HERE / "results"
LIGANDS = ["Il1b", "Tnf"]
RECEPTORS = ["Il1r1", "Il1rap", "Tnfrsf1a", "Tnfrsf1b"]
MYELOID = ["A3", "A9", "A10"]
CELL_TYPES = [
    "SMC", "Fibroblasts", "Macrophages", "Chondrogenic stromal cells",
    "T cells", "Neutrophils", "Dendritic cells",
]


def dense(matrix):
    return matrix.toarray() if sparse.issparse(matrix) else np.asarray(matrix)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    aorta = ad.read_h5ad(DATASET / "02_all_cell_annotation/results/Ascending_all_cells_FINAL.h5ad")
    smc = ad.read_h5ad(DATASET / "03_smc_subclustering/results/Ascending_SMC_only_scCobra_Leiden.h5ad")
    metadata = aorta.obs
    counts = aorta[:, LIGANDS].layers["counts"]
    detected = pd.DataFrame(dense(counts) > 0, index=aorta.obs_names, columns=LIGANDS)
    positive_counts = detected.groupby(
        [metadata["condition"], metadata["cluster_cell_type"]], observed=True,
    ).sum()
    positive_counts = positive_counts.reindex(
        pd.MultiIndex.from_product(
            [["0M", "4M"], CELL_TYPES], names=["condition", "cluster_cell_type"],
        ),
        fill_value=0,
    )
    positive_counts.to_csv(OUTPUT / "cytokine_positive_counts.tsv", sep="\t")

    myeloid = metadata.loc[metadata["main_Leiden"].isin(MYELOID)]
    groups = [myeloid["main_Leiden"], myeloid["condition"]]
    myeloid_counts = detected.loc[myeloid.index].groupby(groups, observed=True).sum()
    myeloid_counts["n_cells"] = myeloid.groupby(groups, observed=True).size()
    myeloid_counts.to_csv(OUTPUT / "myeloid_cytokine_detection.tsv", sep="\t")

    genes = LIGANDS + RECEPTORS
    il1r1 = genes.index("Il1r1")
    il1rap = genes.index("Il1rap")
    expression_rows = []
    receptor_rows = []
    for scope, cells, cluster_col in (
        ("main", aorta, "main_Leiden"), ("smc", smc, "smc_only_cluster"),
    ):
        selected = cells[:, genes]
        values = dense(selected.X)
        present = dense(selected.layers["counts"]) > 0
        for (condition, cluster), group in cells.obs.groupby(["condition", cluster_col], observed=True):
            indexes = cells.obs_names.get_indexer(group.index)
            for index, gene in enumerate(genes):
                detected_in_group = present[indexes, index]
                expression_rows.append({
                    "scope": scope, "condition": condition, "cluster": cluster,
                    "gene": gene, "n_cells": len(indexes),
                    "n_detected": int(detected_in_group.sum()),
                    "pct_detected": 100 * detected_in_group.mean(),
                    "mean_log1p_cp5088": float(values[indexes, index].mean()),
                })
            if scope == "smc":
                co_detected = present[indexes, il1r1] & present[indexes, il1rap]
                receptor_rows.append({
                    "condition": condition, "cluster": cluster, "n_cells": len(indexes),
                    "n_co_detected": int(co_detected.sum()),
                    "percent_co_detected": 100 * co_detected.mean(),
                })
    pd.DataFrame(expression_rows).to_csv(OUTPUT / "cluster_cytokine_expression.tsv", sep="\t", index=False)
    pd.DataFrame(receptor_rows).to_csv(OUTPUT / "smc_Il1r1_Il1rap_co_detection.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
