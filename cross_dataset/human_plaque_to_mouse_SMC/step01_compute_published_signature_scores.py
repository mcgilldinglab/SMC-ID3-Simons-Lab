"""Score direction-separated human plaque DEG sets in mouse SMC scRNA-seq."""
from __future__ import annotations


from pathlib import Path


import numpy as np


import pandas as pd


import scanpy as sc


from scipy import sparse


from scipy.stats import mannwhitneyu


ROOT = Path(__file__).resolve().parents[2]


TASK = Path(__file__).resolve().parent


RESULTS = TASK / "results"


MOUSE_H5AD = ROOT / 'mouse_SMC_ID3_KO_multiome/02_scvi_and_clustering/results/ID3_GEX_SMC_label_scvi_scanpy_07.h5ad'


ORTHOLOG = ROOT / 'input_data/reference/orthologs/mouse_human_homologs.txt'


DATASETS = {
    "GSE163154": {
        "de_file": ROOT
        / "human_plaque_microarray_GSE163154/02_IPH_vs_non_IPH_limma/results/"
        "GSE163154_IPH_vs_non_IPH_gene_level_DE_ALL.csv",
        "human_gene": "gene_symbol",
        "logfc": "log2FC_IPH_vs_non_IPH",
        "p": "P.Value",
        "q": "adj.P.Val",
        "positive": "IPH",
        "reference": "non-IPH",
        "short": "IPH vs non-IPH",
    },
    "GSE120521": {
        "de_file": ROOT
        / "human_plaque_RNAseq_GSE120521/02_unstable_vs_stable_limma/results/"
        "GSE120521_unstable_vs_stable_paired_gene_level_DE_ALL.csv",
        "human_gene": "gene_symbol",
        "logfc": "log2FC_unstable_vs_stable_log2FPKMplus1",
        "p": "P.Value",
        "q": "adj.P.Val",
        "positive": "unstable/ruptured",
        "reference": "stable",
        "short": "unstable vs stable",
        "tested": "tested_in_model",
    },
}


BH_Q_CUTOFF = 0.05


N_PERMUTATIONS = 1000


N_BINS = 25


CTRL_SIZE = 50


RANDOM_STATE = 0


CLUSTERS = [f"C{i}" for i in range(10)]


CONDITIONS = ["B6", "ID3", "ApoE", "ID3ApoE"]


def threshold_label(value: float) -> str:
    return str(value).replace(".", "p")


def signature_name(dataset: str, threshold: float, direction: str) -> str:
    return f"{dataset}_q05_log2fc_{threshold_label(threshold)}_{direction}"


def bh_adjust(p_values: np.ndarray) -> np.ndarray:
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def load_human_de(dataset: str, config: dict[str, object]) -> pd.DataFrame:
    frame = pd.read_csv(config["de_file"])
    if "tested" in config:
        frame = frame[frame[config["tested"]].fillna(False).astype(bool)].copy()
    frame = frame[
        [config["human_gene"], config["logfc"], config["p"], config["q"]]
    ].copy()
    frame.columns = ["human_gene", "human_log2FC", "human_p_value", "human_BH_q_value"]
    frame["human_gene"] = (
        frame["human_gene"].astype(str).str.strip().str.upper()
    )
    for column in ["human_log2FC", "human_p_value", "human_BH_q_value"]:
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame = frame.dropna(subset=["human_gene", "human_log2FC", "human_BH_q_value"])
    frame = frame[frame["human_gene"] != ""]
    if frame["human_gene"].duplicated().any():
        duplicates = frame.loc[frame["human_gene"].duplicated(), "human_gene"].head().tolist()
        raise ValueError(f"{dataset}: non-unique gene-level rows: {duplicates}")
    return frame


def create_signature_tables(
    mouse_genes: set[str], ortholog: pd.DataFrame
) -> tuple[dict[str, list[str]], pd.DataFrame, pd.DataFrame]:
    signatures: dict[str, list[str]] = {}
    count_rows: list[dict[str, object]] = []
    all_used_rows: list[pd.DataFrame] = []

    for dataset, config in DATASETS.items():
        human_de = load_human_de(dataset, config)
        for threshold in ((1.0,) if dataset == "GSE163154" else (0.6,)):
            for direction in ("up", "down"):
                if direction == "up":
                    selected_mask = (
                        (human_de["human_BH_q_value"] < BH_Q_CUTOFF)
                        & (human_de["human_log2FC"] > threshold)
                    )
                else:
                    selected_mask = (
                        (human_de["human_BH_q_value"] < BH_Q_CUTOFF)
                        & (human_de["human_log2FC"] < -threshold)
                    )
                selected = human_de.loc[selected_mask].copy()
                name = signature_name(dataset, threshold, direction)
                mapped = selected.merge(
                    ortholog,
                    left_on="human_gene",
                    right_on="HUMAN_GENE_SYM",
                    how="left",
                    validate="one_to_one",
                )
                mapped = mapped.rename(columns={"MOUSE_GENE_SYM": "mouse_gene"})
                mapped["dataset"] = dataset
                mapped["contrast"] = config["short"]
                mapped["log2FC_threshold"] = threshold
                mapped["direction"] = direction
                mapped["signature"] = name
                mapped["has_fixed_one_to_one_mouse_ortholog"] = mapped[
                    "mouse_gene"
                ].notna()
                mapped["mouse_gene_present_in_canonical_raw"] = mapped[
                    "mouse_gene"
                ].isin(mouse_genes)
                mapped["used_by_scanpy_score"] = (
                    mapped["has_fixed_one_to_one_mouse_ortholog"]
                    & mapped["mouse_gene_present_in_canonical_raw"]
                )
                mapped = mapped.sort_values(
                    "human_log2FC", ascending=(direction == "down")
                )
                mapped.to_csv(
                    RESULTS / f"{name}_human_to_mouse_gene_list_ALL.csv", index=False
                )

                used = mapped[mapped["used_by_scanpy_score"]].copy()
                genes = sorted(used["mouse_gene"].astype(str).unique())
                if len(genes) != len(used):
                    raise RuntimeError(f"{name}: unexpected duplicate mouse genes")
                if len(genes) < 2:
                    raise RuntimeError(f"{name}: fewer than two scoreable genes")
                signatures[name] = genes
                all_used_rows.append(used)
                count_rows.append(
                    {
                        "signature": name,
                        "dataset": dataset,
                        "contrast": config["short"],
                        "direction": direction,
                        "BH_q_cutoff_strict_less_than": BH_Q_CUTOFF,
                        "absolute_log2FC_cutoff_strict_greater_than": threshold,
                        "n_human_DEGs": int(len(selected)),
                        "n_with_fixed_one_to_one_mouse_ortholog": int(
                            mapped["has_fixed_one_to_one_mouse_ortholog"].sum()
                        ),
                        "n_mouse_genes_used_by_scanpy": int(len(genes)),
                    }
                )

    count_table = pd.DataFrame(count_rows)
    all_used = pd.concat(all_used_rows, ignore_index=True)
    count_table.to_csv(RESULTS / "signature_gene_counts.csv", index=False)
    all_used.to_csv(RESULTS / "all_signature_genes_used_by_scanpy.csv", index=False)
    return signatures, count_table, all_used


def calculate_cluster_gene_means(
    expression: sparse.spmatrix | np.ndarray,
    cluster_labels: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    means = []
    rest_means = []
    n_total = expression.shape[0]
    total_sum = np.asarray(expression.sum(axis=0)).ravel()
    for cluster in CLUSTERS:
        mask = cluster_labels == cluster
        n_cluster = int(mask.sum())
        if n_cluster == 0 or n_cluster == n_total:
            raise RuntimeError(f"Invalid cluster size for {cluster}: {n_cluster}")
        cluster_sum = np.asarray(expression[mask].sum(axis=0)).ravel()
        means.append(cluster_sum / n_cluster)
        rest_means.append((total_sum - cluster_sum) / (n_total - n_cluster))
    return np.vstack(means), np.vstack(rest_means)


def scanpy_expression_bins(
    expression: sparse.spmatrix | np.ndarray, var_names: pd.Index
) -> pd.Series:
    if sparse.issparse(expression):
        global_means = np.asarray(expression.mean(axis=0)).ravel()
    else:
        global_means = np.nanmean(expression, axis=0)
    observed_average = pd.Series(global_means, index=var_names)
    observed_average = observed_average[np.isfinite(observed_average)]
    n_items = int(np.round(len(observed_average) / (N_BINS - 1)))
    return observed_average.rank(method="min") // n_items


def matched_gene_set_permutation(
    signature: str,
    genes: list[str],
    direction: str,
    observed_effects: np.ndarray,
    expression_bins: pd.Series,
    cluster_means: np.ndarray,
    rest_means: np.ndarray,
) -> pd.DataFrame:
    """Test cluster-versus-rest effects with expression-matched gene sets."""

    gene_positions = pd.Series(
        np.arange(len(expression_bins), dtype=int), index=expression_bins.index
    )
    real_set = set(genes)
    signature_bins = expression_bins.loc[genes]
    bin_counts = signature_bins.value_counts().sort_index()
    bin_to_names = {
        bin_value: expression_bins.index[expression_bins == bin_value].to_numpy()
        for bin_value in bin_counts.index
    }
    rng = np.random.RandomState(RANDOM_STATE + sum(ord(char) for char in signature))
    delta_by_gene = cluster_means - rest_means
    null_effects = np.empty((N_PERMUTATIONS, len(CLUSTERS)), dtype=float)

    for iteration in range(N_PERMUTATIONS):
        random_target: list[str] = []
        for bin_value, count in bin_counts.items():
            candidates = np.asarray(
                [name for name in bin_to_names[bin_value] if name not in real_set],
                dtype=object,
            )
            if len(candidates) < int(count):
                raise RuntimeError(
                    f"{signature}: insufficient null genes in expression bin {bin_value}"
                )
            chosen = rng.choice(candidates, size=int(count), replace=False)
            random_target.extend(chosen.tolist())
        random_target_set = set(random_target)

        controls: set[str] = set()
        for bin_value in bin_counts.index:
            candidates = bin_to_names[bin_value].copy()
            rng.shuffle(candidates)
            controls.update(candidates[:CTRL_SIZE].tolist())
        controls -= random_target_set
        if not controls:
            raise RuntimeError(f"{signature}: empty permutation control set")

        target_positions = gene_positions.loc[list(random_target_set)].to_numpy()
        control_positions = gene_positions.loc[list(controls)].to_numpy()
        null_delta = (
            delta_by_gene[:, target_positions].mean(axis=1)
            - delta_by_gene[:, control_positions].mean(axis=1)
        )
        null_effects[iteration, :] = (
            null_delta if direction == "up" else -null_delta
        )

    rows = []
    for cluster_index, cluster in enumerate(CLUSTERS):
        null_values = null_effects[:, cluster_index]
        observed = float(observed_effects[cluster_index])
        empirical_p = float((1 + np.sum(null_values >= observed)) / (1 + N_PERMUTATIONS))
        null_sd = float(np.std(null_values, ddof=1))
        rows.append(
            {
                "signature": signature,
                "cluster": cluster,
                "observed_disease_concordant_cluster_vs_rest_effect": observed,
                "null_mean": float(np.mean(null_values)),
                "null_sd": null_sd,
                "null_z_score": (
                    float((observed - np.mean(null_values)) / null_sd)
                    if null_sd > 0
                    else np.nan
                ),
                "one_sided_empirical_p": empirical_p,
                "n_expression_matched_gene_set_permutations": N_PERMUTATIONS,
            }
        )
    result = pd.DataFrame(rows)
    result["BH_q_across_C0_C9_within_signature"] = bh_adjust(
        result["one_sided_empirical_p"].to_numpy()
    )
    return result


def summarize_scores(
    per_cell: pd.DataFrame,
    signature_metadata: pd.DataFrame,
    expression_bins: pd.Series,
    cluster_means: np.ndarray,
    rest_means: np.ndarray,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    cluster_rows: list[dict[str, object]] = []
    condition_rows: list[dict[str, object]] = []
    permutation_tables: list[pd.DataFrame] = []

    for metadata in signature_metadata.itertuples(index=False):
        signature = metadata.signature
        direction = metadata.direction
        score_values = per_cell[signature].to_numpy(dtype=float)
        observed_effects = []
        for cluster in CLUSTERS:
            cluster_mask = per_cell["cluster"].eq(cluster).to_numpy()
            group = score_values[cluster_mask]
            rest = score_values[~cluster_mask]
            raw_delta = float(np.mean(group) - np.mean(rest))
            disease_effect = raw_delta if direction == "up" else -raw_delta
            u_statistic = float(
                mannwhitneyu(group, rest, alternative="two-sided", method="asymptotic").statistic
            )
            raw_auroc = u_statistic / (len(group) * len(rest))
            concordant_auroc = raw_auroc if direction == "up" else 1.0 - raw_auroc
            observed_effects.append(disease_effect)
            cluster_rows.append(
                {
                    "signature": signature,
                    "dataset": metadata.dataset,
                    "contrast": metadata.contrast,
                    "direction": direction,
                    "log2FC_threshold": metadata.absolute_log2FC_cutoff_strict_greater_than,
                    "cluster": cluster,
                    "n_cells": int(len(group)),
                    "mean_scanpy_score": float(np.mean(group)),
                    "median_scanpy_score": float(np.median(group)),
                    "sd_scanpy_score": float(np.std(group, ddof=1)),
                    "fraction_cells_score_gt_zero": float(np.mean(group > 0)),
                    "raw_mean_score_difference_cluster_minus_rest": raw_delta,
                    "disease_concordant_effect_cluster_vs_rest": disease_effect,
                    "raw_score_AUROC_cluster_vs_rest": raw_auroc,
                    "disease_concordant_AUROC": concordant_auroc,
                    "disease_concordant_cliffs_delta": 2 * concordant_auroc - 1,
                }
            )
            for condition in CONDITIONS:
                condition_mask = cluster_mask & per_cell["condition"].eq(condition).to_numpy()
                values = score_values[condition_mask]
                condition_rows.append(
                    {
                        "signature": signature,
                        "dataset": metadata.dataset,
                        "contrast": metadata.contrast,
                        "direction": direction,
                        "log2FC_threshold": metadata.absolute_log2FC_cutoff_strict_greater_than,
                        "cluster": cluster,
                        "condition": condition,
                        "n_cells": int(len(values)),
                        "mean_scanpy_score": float(np.mean(values)) if len(values) else np.nan,
                        "median_scanpy_score": float(np.median(values)) if len(values) else np.nan,
                        "sd_scanpy_score": float(np.std(values, ddof=1)) if len(values) > 1 else np.nan,
                    }
                )

        genes = signature_metadata.loc[
            signature_metadata["signature"].eq(signature), "mouse_genes"
        ].iloc[0]
        permutation_tables.append(
            matched_gene_set_permutation(
                signature=signature,
                genes=genes,
                direction=direction,
                observed_effects=np.asarray(observed_effects),
                expression_bins=expression_bins,
                cluster_means=cluster_means,
                rest_means=rest_means,
            )
        )

    cluster_summary = pd.DataFrame(cluster_rows)
    cluster_summary["mean_raw_score_rank_descending"] = (
        cluster_summary.groupby("signature")["mean_scanpy_score"]
        .rank(method="min", ascending=False)
        .astype(int)
    )
    cluster_summary["disease_concordant_effect_rank_descending"] = (
        cluster_summary.groupby("signature")["disease_concordant_effect_cluster_vs_rest"]
        .rank(method="min", ascending=False)
        .astype(int)
    )
    condition_summary = pd.DataFrame(condition_rows)
    permutation = pd.concat(permutation_tables, ignore_index=True)
    cluster_summary = cluster_summary.merge(
        permutation,
        on=["signature", "cluster"],
        how="left",
        validate="one_to_one",
    )
    return cluster_summary, condition_summary, permutation


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(MOUSE_H5AD)
    if adata.raw is None:
        raise RuntimeError("Canonical mouse object has no .raw expression matrix")
    required_obs = {"leiden", "sample"}
    if not required_obs.issubset(adata.obs.columns):
        raise RuntimeError(f"Missing obs columns: {required_obs - set(adata.obs.columns)}")

    cluster = "C" + adata.obs["leiden"].astype(str)
    if set(cluster) != set(CLUSTERS):
        raise RuntimeError(f"Unexpected Leiden clusters: {sorted(set(cluster))}")
    if not set(adata.obs["sample"].astype(str)).issubset(CONDITIONS):
        raise RuntimeError("Unexpected mouse condition labels")

    ortholog = pd.read_csv(ORTHOLOG, sep="\t").drop_duplicates()
    if ortholog["HUMAN_GENE_SYM"].duplicated().any() or ortholog["MOUSE_GENE_SYM"].duplicated().any():
        raise RuntimeError("Ortholog table is not fixed one-to-one")
    ortholog["HUMAN_GENE_SYM"] = ortholog["HUMAN_GENE_SYM"].astype(str).str.upper()

    mouse_genes = set(adata.raw.var_names.astype(str))
    signatures, gene_counts, all_used = create_signature_tables(mouse_genes, ortholog)
    metadata = gene_counts.copy()
    metadata["mouse_genes"] = metadata["signature"].map(signatures)

    for name, genes in signatures.items():
        sc.tl.score_genes(
            adata,
            gene_list=genes,
            ctrl_size=CTRL_SIZE,
            gene_pool=None,
            n_bins=N_BINS,
            score_name=name,
            random_state=RANDOM_STATE,
            copy=False,
            use_raw=None,
        )

    per_cell = pd.DataFrame(
        {
            "cell_id": adata.obs_names.astype(str),
            "cluster": cluster.to_numpy(),
            "condition": adata.obs["sample"].astype(str).to_numpy(),
        }
    )
    for name in signatures:
        per_cell[name] = adata.obs[name].astype(float).to_numpy()
    if not np.isfinite(per_cell[list(signatures)].to_numpy()).all():
        raise RuntimeError("Non-finite Scanpy scores were produced")
    per_cell.to_csv(
        RESULTS / "mouse_single_cell_signature_scores.csv.gz",
        index=False,
    )

    raw_expression = adata.raw.X
    cluster_labels = per_cell["cluster"].to_numpy()
    cluster_gene_means, rest_gene_means = calculate_cluster_gene_means(
        raw_expression, cluster_labels
    )
    expression_bins = scanpy_expression_bins(raw_expression, adata.raw.var_names)
    cluster_summary, condition_summary, permutation = summarize_scores(
        per_cell,
        metadata,
        expression_bins,
        cluster_gene_means,
        rest_gene_means,
    )
    cluster_summary.to_csv(RESULTS / "mouse_C0_C9_scanpy_score_summary.csv", index=False)
    condition_summary.to_csv(
        RESULTS / "mouse_C0_C9_by_condition_scanpy_score_summary.csv", index=False
    )
    permutation.to_csv(
        RESULTS / "mouse_C0_C9_expression_matched_gene_set_permutation_statistics.csv",
        index=False,
    )

    print('Published signatures computed: GSE163154 FC1.0; GSE120521 FC0.6', flush=True)


if __name__ == "__main__":
    main()
