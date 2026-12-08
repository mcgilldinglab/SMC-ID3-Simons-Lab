"""Summarize death- and stress-associated RNA expression in C3 and C6."""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CONDITIONS = {"B6": "G1", "ID3": "G2", "ApoE": "G3", "ID3ApoE": "G4"}
GENE_SETS = {
    "Ferroptosis": ["Slc7a11", "Txnrd1", "Acsl3", "Acsl4", "Cp", "Slc3a2", "Bach1",
        "Trf", "Steap3"],
    "TNF response": ["Traf3", "Rps6kb1", "Ext1", "Abcb1a", "Abcb1b", "Ccl2", "Cx3cl1",
        "Vcam1", "Sele", "Sfrp1", "Bag4", "Birc2", "Birc3", "Zfp36",
        "Ctsk", "Cx3cr1", "Cyp1b1", "Cdk5r1", "Zfp36l2", "Sphk1", "Adam17",
        "Cxcl16", "Edn1", "Tnfrsf11b", "Thbs1", "Tnfaip3", "Tnfrsf1b", "Eda2r"],
    "TRAIL": ["Tnfrsf23", "Tnfrsf10b"],
}


def main():
    atlas = ad.read_h5ad(
        HERE.parent / "02_scvi_and_clustering/results/ID3_GEX_SMC_label_scvi_scanpy_07.h5ad"
    )
    clusters = atlas.obs["leiden"].astype(str)
    selected = atlas[clusters.isin(["3", "6"])]
    programme = {gene: group for group, genes in GENE_SETS.items() for gene in genes}
    genes = list(programme)
    values = selected.raw[:, genes].X
    if hasattr(values, "toarray"):
        values = values.toarray()
    expression = pd.DataFrame(values, index=selected.obs_names, columns=genes)
    cluster = "C" + selected.obs["leiden"].astype(str)
    condition = selected.obs["sample"].astype(str).map(CONDITIONS)

    summaries = []
    for (label, sample), cells in expression.groupby([cluster, condition], observed=True):
        measurements = cells.to_numpy(dtype=np.float64)
        detected = (measurements > 0).sum(axis=0)
        summaries.append(pd.DataFrame({
            "cluster": label, "condition": sample, "gene": genes,
            "programme": [programme[gene] for gene in genes], "n_cells": len(cells),
            "n_expressing": detected, "percent_expressing": 100 * (detected / len(cells)),
            "mean_log_normalized_expression": measurements.mean(axis=0),
        }))
    output = HERE / "results"
    output.mkdir(exist_ok=True)
    pd.concat(summaries, ignore_index=True).to_csv(
        output / "C3_C6_stress_gene_expression.csv", index=False
    )


if __name__ == "__main__":
    main()
