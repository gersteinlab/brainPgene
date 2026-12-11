#!/usr/bin/env python3
"""Cross-species conservation of temporally dynamic pseudogenes.

The analysis uses human-source ENSG identifiers retained in the macaque
lift-over annotation to define a common set of pseudogene loci. It evaluates:

1. Gene-level TD overlap.
2. Matched gene-region TD overlap.
3. Region-stratified overlap significance.
4. Conditional trajectory-category concordance.
5. Sensitivity to mutual detectability in matched regions.

Mutual detectability is defined as FPKM > 0.5 in at least a specified fraction
of samples from the same region in both species.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

# Keep plotting caches inside a writable temporary location.
os.environ.setdefault("MPLCONFIGDIR", "/tmp/brain_pgene_matplotlib")
os.environ.setdefault("XDG_CACHE_HOME", "/tmp/brain_pgene_cache")
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
Path(os.environ["XDG_CACHE_HOME"]).mkdir(parents=True, exist_ok=True)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import hypergeom


REGIONS = [
    "A1C",
    "AMY",
    "CBC",
    "DFC",
    "HIP",
    "IPC",
    "ITC",
    "M1C",
    "MD",
    "MFC",
    "OFC",
    "S1C",
    "STC",
    "STR",
    "V1C",
    "VFC",
]
TRAJECTORIES = ["Falling", "Rising", "U-shaped", "Inverted U-shaped"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--root",
        type=Path,
        default=Path.cwd(),
        help="Study data directory (defaults to the working directory).",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("temporal_dynamic_expression/cross_species_ortholog"),
        help="Output directory, relative to --root unless absolute.",
    )
    parser.add_argument(
        "--permutations",
        type=int,
        default=100_000,
        help="Monte Carlo replicates for stratified tests.",
    )
    parser.add_argument("--seed", type=int, default=20260723)
    return parser.parse_args()


def read_inputs(root: Path):
    human_expr = pd.read_csv(
        root / "quantification/BrainSpan/pgene_expression_BrainSpan.tsv",
        sep="\t",
        index_col=0,
    )
    macaque_expr = pd.read_csv(
        root / "quantification/NHP_macaque/pgene_expression_NHP_macaque.tsv",
        sep="\t",
        index_col=0,
    )
    human_meta = pd.read_csv(
        root / "metadata/BrainSpan/meta_RNAseq_bam_BrainSpan.csv"
    )
    macaque_meta = pd.read_csv(
        root / "metadata/NHP_macaque/meta_RNAseq_bam_Macaque.csv",
        encoding="utf-8-sig",
    )
    human_td = pd.read_csv(
        root / "temporal_dynamic_expression/human_TDgene.txt", sep="\t"
    )
    macaque_td = pd.read_csv(
        root / "temporal_dynamic_expression/macaque_TDgene.txt", sep="\t"
    )
    return (
        human_expr,
        macaque_expr,
        human_meta,
        macaque_meta,
        human_td,
        macaque_td,
    )


def validate_and_prepare(
    human_expr: pd.DataFrame,
    macaque_expr: pd.DataFrame,
    human_meta: pd.DataFrame,
    macaque_meta: pd.DataFrame,
    human_td: pd.DataFrame,
    macaque_td: pd.DataFrame,
):
    human_expr.index = human_expr.index.astype(str)
    macaque_expr.index = macaque_expr.index.astype(str)
    common_genes = sorted(set(human_expr.index) & set(macaque_expr.index))

    if len(common_genes) != 2488:
        raise ValueError(f"Expected 2,488 common pseudogenes; found {len(common_genes)}")

    human_columns_by_region = {}
    human_meta_indexed = human_meta.set_index("specimenID")
    if set(human_expr.columns) != set(human_meta_indexed.index):
        missing = set(human_expr.columns) - set(human_meta_indexed.index)
        raise ValueError(f"Human expression columns missing from metadata: {sorted(missing)[:5]}")
    for region in REGIONS:
        human_columns_by_region[region] = [
            col
            for col in human_expr.columns
            if human_meta_indexed.loc[col, "tissue"] == region
        ]

    macaque_meta = macaque_meta.copy()
    macaque_meta["expression_column"] = macaque_meta["File_Name"].str.replace(
        r"\.bam$", "", regex=True
    )
    macaque_meta_indexed = macaque_meta.set_index("expression_column")
    if set(macaque_expr.columns) != set(macaque_meta_indexed.index):
        missing = set(macaque_expr.columns) - set(macaque_meta_indexed.index)
        raise ValueError(
            f"Macaque expression columns missing from metadata: {sorted(missing)[:5]}"
        )
    macaque_columns_by_region = {}
    for region in REGIONS:
        macaque_columns_by_region[region] = [
            col
            for col in macaque_expr.columns
            if macaque_meta_indexed.loc[col, "tissue"] == region
        ]

    for region in REGIONS:
        if not human_columns_by_region[region] or not macaque_columns_by_region[region]:
            raise ValueError(f"Missing samples for matched region {region}")

    human_td = human_td[
        human_td["gene"].astype(str).isin(common_genes)
        & human_td["region"].isin(REGIONS)
    ].copy()
    macaque_td = macaque_td[
        macaque_td["gene"].astype(str).isin(common_genes)
        & macaque_td["region"].isin(REGIONS)
    ].copy()
    human_td["gene"] = human_td["gene"].astype(str)
    macaque_td["gene"] = macaque_td["gene"].astype(str)

    duplicate_h = human_td.duplicated(["gene", "region"]).sum()
    duplicate_m = macaque_td.duplicated(["gene", "region"]).sum()
    if duplicate_h or duplicate_m:
        raise ValueError(
            f"Duplicate gene-region TD records: human={duplicate_h}, macaque={duplicate_m}"
        )

    invalid_h = set(human_td["type"]) - set(TRAJECTORIES)
    invalid_m = set(macaque_td["type"]) - set(TRAJECTORIES)
    if invalid_h or invalid_m:
        raise ValueError(f"Unexpected trajectory labels: human={invalid_h}, macaque={invalid_m}")

    return (
        common_genes,
        human_columns_by_region,
        macaque_columns_by_region,
        human_td,
        macaque_td,
    )


def compute_detection_fractions(
    expr: pd.DataFrame,
    common_genes: list[str],
    columns_by_region: dict[str, list[str]],
    fpkm_cutoff: float = 0.5,
) -> pd.DataFrame:
    rows = []
    subset = expr.loc[common_genes]
    for region in REGIONS:
        cols = columns_by_region[region]
        fractions = (subset[cols] > fpkm_cutoff).mean(axis=1)
        rows.append(
            pd.DataFrame(
                {
                    "gene": common_genes,
                    "region": region,
                    "detection_fraction": fractions.to_numpy(),
                    "n_samples": len(cols),
                }
            )
        )
    return pd.concat(rows, ignore_index=True)


def exact_stratified_overlap_p(region_rows: list[dict], observed: int) -> float:
    distribution = np.array([1.0])
    for row in region_rows:
        n_universe = int(row["eligible_pairs"])
        n_human_td = int(row["human_td_pairs"])
        n_macaque_td = int(row["macaque_td_pairs"])
        lower = max(0, n_macaque_td - (n_universe - n_human_td))
        upper = min(n_human_td, n_macaque_td)
        support = np.arange(lower, upper + 1)
        pmf = hypergeom.pmf(support, n_universe, n_human_td, n_macaque_td)
        padded = np.zeros(upper + 1)
        padded[support] = pmf
        distribution = np.convolve(distribution, padded)
    return float(distribution[observed:].sum())


def stratified_overlap_permutation(
    region_rows: list[dict], n_perm: int, rng: np.random.Generator
) -> np.ndarray:
    null_counts = np.zeros(n_perm, dtype=np.int16)
    for row in region_rows:
        n_universe = int(row["eligible_pairs"])
        n_human_td = int(row["human_td_pairs"])
        n_macaque_td = int(row["macaque_td_pairs"])
        null_counts += rng.hypergeometric(
            n_human_td,
            n_universe - n_human_td,
            n_macaque_td,
            size=n_perm,
        ).astype(np.int16)
    return null_counts


def conditional_trajectory_permutation(
    shared: pd.DataFrame,
    macaque_td_by_region: dict[str, pd.DataFrame],
    n_perm: int,
    rng: np.random.Generator,
    chunk_size: int = 5000,
) -> np.ndarray:
    null_same = np.zeros(n_perm, dtype=np.int16)
    for region in REGIONS:
        shared_region = shared[shared["region"] == region]
        if shared_region.empty:
            continue
        human_types = shared_region["type_human"].to_numpy()
        macaque_pool = macaque_td_by_region[region]["type"].to_numpy()
        sample_size = len(human_types)
        if sample_size > len(macaque_pool):
            raise ValueError(f"Shared events exceed macaque TD events in {region}")

        start = 0
        while start < n_perm:
            stop = min(start + chunk_size, n_perm)
            block = stop - start
            random_keys = rng.random((block, len(macaque_pool)))
            ordered_indices = np.argsort(random_keys, axis=1)[:, :sample_size]
            sampled_types = macaque_pool[ordered_indices]
            null_same[start:stop] += (sampled_types == human_types).sum(axis=1)
            start = stop
    return null_same


def analyze_threshold(
    label: str,
    fraction_threshold: float | None,
    common_genes: list[str],
    human_td: pd.DataFrame,
    macaque_td: pd.DataFrame,
    human_detection: pd.DataFrame,
    macaque_detection: pd.DataFrame,
    n_perm: int,
    seed: int,
):
    detection = human_detection.merge(
        macaque_detection,
        on=["gene", "region"],
        suffixes=("_human", "_macaque"),
        validate="one_to_one",
    )
    if fraction_threshold is None:
        detection["eligible"] = True
    else:
        detection["eligible"] = (
            (detection["detection_fraction_human"] >= fraction_threshold)
            & (detection["detection_fraction_macaque"] >= fraction_threshold)
        )

    eligible_by_region = {
        region: set(
            detection.loc[
                (detection["region"] == region) & detection["eligible"], "gene"
            ]
        )
        for region in REGIONS
    }

    region_rows = []
    shared_frames = []
    human_frames = []
    macaque_frames = []
    macaque_td_by_region = {}
    for region in REGIONS:
        eligible = eligible_by_region[region]
        h = human_td[
            (human_td["region"] == region) & human_td["gene"].isin(eligible)
        ][["gene", "region", "type"]].copy()
        m = macaque_td[
            (macaque_td["region"] == region) & macaque_td["gene"].isin(eligible)
        ][["gene", "region", "type"]].copy()
        macaque_td_by_region[region] = m
        human_frames.append(h)
        macaque_frames.append(m)
        shared = h.merge(
            m,
            on=["gene", "region"],
            suffixes=("_human", "_macaque"),
            validate="one_to_one",
        )
        shared_frames.append(shared)
        expected = len(h) * len(m) / len(eligible) if eligible else np.nan
        region_rows.append(
            {
                "threshold": label,
                "region": region,
                "eligible_pairs": len(eligible),
                "human_td_pairs": len(h),
                "macaque_td_pairs": len(m),
                "shared_td_pairs": len(shared),
                "expected_shared_pairs": expected,
                "fold_enrichment": len(shared) / expected if expected > 0 else np.nan,
                "human_samples": int(
                    detection.loc[
                        detection["region"] == region, "n_samples_human"
                    ].iloc[0]
                ),
                "macaque_samples": int(
                    detection.loc[
                        detection["region"] == region, "n_samples_macaque"
                    ].iloc[0]
                ),
            }
        )

    shared_all = pd.concat(shared_frames, ignore_index=True)
    human_all = pd.concat(human_frames, ignore_index=True)
    macaque_all = pd.concat(macaque_frames, ignore_index=True)
    observed_overlap = int(shared_all.shape[0])
    expected_overlap = float(
        np.nansum([row["expected_shared_pairs"] for row in region_rows])
    )

    overlap_rng = np.random.default_rng(seed)
    overlap_null = stratified_overlap_permutation(region_rows, n_perm, overlap_rng)
    overlap_empirical_p = float(
        (np.count_nonzero(overlap_null >= observed_overlap) + 1) / (n_perm + 1)
    )
    overlap_exact_p = exact_stratified_overlap_p(region_rows, observed_overlap)

    # A stricter test asks whether shared TD genes occur in the same regions
    # more often than expected after preserving each gene's number of TD
    # regions in both species. This separates gene-level TD sharing from
    # regional localization.
    human_regions_by_gene = (
        human_all.groupby("gene")["region"].apply(set).to_dict()
    )
    macaque_regions_by_gene = (
        macaque_all.groupby("gene")["region"].apply(set).to_dict()
    )
    eligible_regions_by_gene = (
        detection.loc[detection["eligible"]]
        .groupby("gene")["region"]
        .apply(set)
        .to_dict()
    )
    shared_td_genes = sorted(
        set(human_regions_by_gene) & set(macaque_regions_by_gene)
    )
    gene_stratified_rows = []
    for gene in shared_td_genes:
        eligible_regions = eligible_regions_by_gene.get(gene, set())
        human_regions = human_regions_by_gene[gene] & eligible_regions
        macaque_regions = macaque_regions_by_gene[gene] & eligible_regions
        observed_regions = len(human_regions & macaque_regions)
        expected_regions = (
            len(human_regions) * len(macaque_regions) / len(eligible_regions)
            if eligible_regions
            else np.nan
        )
        gene_stratified_rows.append(
            {
                "threshold": label,
                "gene": gene,
                "eligible_pairs": len(eligible_regions),
                "human_td_pairs": len(human_regions),
                "macaque_td_pairs": len(macaque_regions),
                "shared_td_pairs": observed_regions,
                "expected_shared_pairs": expected_regions,
                "fold_enrichment": (
                    observed_regions / expected_regions
                    if expected_regions > 0
                    else np.nan
                ),
            }
        )
    observed_gene_stratified = int(
        sum(row["shared_td_pairs"] for row in gene_stratified_rows)
    )
    expected_gene_stratified = float(
        np.nansum([row["expected_shared_pairs"] for row in gene_stratified_rows])
    )
    gene_overlap_rng = np.random.default_rng(seed + 2)
    gene_overlap_null = stratified_overlap_permutation(
        gene_stratified_rows, n_perm, gene_overlap_rng
    )
    gene_overlap_empirical_p = float(
        (
            np.count_nonzero(gene_overlap_null >= observed_gene_stratified)
            + 1
        )
        / (n_perm + 1)
    )
    gene_overlap_exact_p = exact_stratified_overlap_p(
        gene_stratified_rows, observed_gene_stratified
    )

    observed_same = int(
        (shared_all["type_human"] == shared_all["type_macaque"]).sum()
    )
    if observed_overlap:
        trajectory_rng = np.random.default_rng(seed + 1)
        same_null = conditional_trajectory_permutation(
            shared_all,
            macaque_td_by_region,
            n_perm,
            trajectory_rng,
        )
        same_expected = float(same_null.mean())
        same_empirical_p = float(
            (np.count_nonzero(same_null >= observed_same) + 1) / (n_perm + 1)
        )
        same_fraction = observed_same / observed_overlap
        expected_same_fraction = same_expected / observed_overlap
    else:
        same_null = np.zeros(n_perm, dtype=np.int16)
        same_expected = np.nan
        same_empirical_p = np.nan
        same_fraction = np.nan
        expected_same_fraction = np.nan

    summary = {
        "threshold": label,
        "detection_fraction_cutoff": (
            "none" if fraction_threshold is None else fraction_threshold
        ),
        "eligible_gene_region_pairs": int(detection["eligible"].sum()),
        "human_td_pairs": int(sum(row["human_td_pairs"] for row in region_rows)),
        "macaque_td_pairs": int(sum(row["macaque_td_pairs"] for row in region_rows)),
        "shared_td_pairs": observed_overlap,
        "expected_shared_pairs_stratified": expected_overlap,
        "fold_enrichment_stratified": (
            observed_overlap / expected_overlap if expected_overlap > 0 else np.nan
        ),
        "overlap_permutation_p": overlap_empirical_p,
        "overlap_exact_stratified_p": overlap_exact_p,
        "shared_td_genes_in_eligible_pairs": len(shared_td_genes),
        "same_region_pairs_among_shared_td_genes": observed_gene_stratified,
        "expected_same_region_pairs_gene_stratified": expected_gene_stratified,
        "same_region_fold_gene_stratified": (
            observed_gene_stratified / expected_gene_stratified
            if expected_gene_stratified > 0
            else np.nan
        ),
        "same_region_permutation_p_gene_stratified": gene_overlap_empirical_p,
        "same_region_exact_p_gene_stratified": gene_overlap_exact_p,
        "same_trajectory_pairs": observed_same,
        "same_trajectory_fraction": same_fraction,
        "expected_same_pairs_conditional": same_expected,
        "expected_same_fraction_conditional": expected_same_fraction,
        "trajectory_permutation_p": same_empirical_p,
        "permutations": n_perm,
    }
    return (
        summary,
        pd.DataFrame(region_rows),
        pd.DataFrame(gene_stratified_rows),
        shared_all,
        detection,
        overlap_null,
        gene_overlap_null,
        same_null,
    )


def gene_level_analysis(
    common_genes: list[str], human_td: pd.DataFrame, macaque_td: pd.DataFrame
) -> dict:
    human_genes = set(human_td["gene"])
    macaque_genes = set(macaque_td["gene"])
    shared = human_genes & macaque_genes
    n_total = len(common_genes)
    expected = len(human_genes) * len(macaque_genes) / n_total
    p_value = hypergeom.sf(
        len(shared) - 1, n_total, len(human_genes), len(macaque_genes)
    )
    return {
        "orthologous_pseudogenes": n_total,
        "human_td_genes": len(human_genes),
        "macaque_td_genes": len(macaque_genes),
        "shared_td_genes": len(shared),
        "expected_shared_td_genes": expected,
        "fold_enrichment": len(shared) / expected,
        "hypergeometric_p": p_value,
    }


def make_plots(
    sensitivity: pd.DataFrame,
    primary_regions: pd.DataFrame,
    outdir: Path,
):
    plt.rcParams.update({"font.size": 10})
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))

    x = np.arange(len(sensitivity))
    axes[0].plot(
        x,
        sensitivity["fold_enrichment_stratified"],
        marker="o",
        color="#276FBF",
        linewidth=2,
        label="Region-stratified across genes",
    )
    axes[0].plot(
        x,
        sensitivity["same_region_fold_gene_stratified"],
        marker="o",
        color="#D1495B",
        linewidth=2,
        label="Gene-stratified across regions",
    )
    axes[0].axhline(1, color="0.5", linestyle="--", linewidth=1)
    axes[0].set_yscale("log")
    axes[0].set_ylim(0.85, 14)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(sensitivity["threshold"])
    axes[0].set_ylabel("Observed / expected shared TD pairs")
    axes[0].set_xlabel("Mutual detectability threshold")
    axes[0].set_title("Overlap enrichment sensitivity")
    axes[0].legend(frameon=False, fontsize=8)

    axes[1].plot(
        x,
        sensitivity["same_trajectory_fraction"],
        marker="o",
        label="Observed",
        color="#008B72",
        linewidth=2,
    )
    axes[1].plot(
        x,
        sensitivity["expected_same_fraction_conditional"],
        marker="o",
        label="Permutation expectation",
        color="#8A8F98",
        linewidth=2,
    )
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(sensitivity["threshold"])
    axes[1].set_ylabel("Same-trajectory fraction")
    axes[1].set_xlabel("Mutual detectability threshold")
    axes[1].set_title("Trajectory concordance sensitivity")
    axes[1].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(outdir / "threshold_sensitivity.png", dpi=300)
    fig.savefig(outdir / "threshold_sensitivity.pdf")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9.5, 4.8))
    positions = np.arange(len(primary_regions))
    ax.bar(
        positions - 0.18,
        primary_regions["shared_td_pairs"],
        width=0.36,
        label="Observed",
        color="#276FBF",
    )
    ax.bar(
        positions + 0.18,
        primary_regions["expected_shared_pairs"],
        width=0.36,
        label="Expected",
        color="#A7B0BE",
    )
    ax.set_xticks(positions)
    ax.set_xticklabels(primary_regions["region"], rotation=45, ha="right")
    ax.set_ylabel("Shared TD gene-region pairs")
    ax.set_title("Region-stratified TD overlap at 10% mutual detectability")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(outdir / "region_observed_expected_primary.png", dpi=300)
    fig.savefig(outdir / "region_observed_expected_primary.pdf")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    root = args.root.resolve()
    outdir = args.outdir
    if not outdir.is_absolute():
        outdir = root / outdir
    outdir.mkdir(parents=True, exist_ok=True)

    inputs = read_inputs(root)
    (
        human_expr,
        macaque_expr,
        human_meta,
        macaque_meta,
        human_td_raw,
        macaque_td_raw,
    ) = inputs
    (
        common_genes,
        human_columns_by_region,
        macaque_columns_by_region,
        human_td,
        macaque_td,
    ) = validate_and_prepare(*inputs)

    human_detection = compute_detection_fractions(
        human_expr, common_genes, human_columns_by_region
    )
    macaque_detection = compute_detection_fractions(
        macaque_expr, common_genes, macaque_columns_by_region
    )

    gene_summary = gene_level_analysis(common_genes, human_td, macaque_td)
    pd.DataFrame([gene_summary]).to_csv(
        outdir / "gene_level_summary.tsv", sep="\t", index=False
    )

    threshold_specs = [
        ("All", None),
        ("5%", 0.05),
        ("10%", 0.10),
        ("20%", 0.20),
        ("30%", 0.30),
        ("50%", 0.50),
    ]
    summaries = []
    primary_outputs = None
    for i, (label, threshold) in enumerate(threshold_specs):
        result = analyze_threshold(
            label,
            threshold,
            common_genes,
            human_td,
            macaque_td,
            human_detection,
            macaque_detection,
            args.permutations,
            args.seed + i * 100,
        )
        (
            summary,
            region_table,
            gene_stratified_table,
            shared_table,
            detection_table,
            overlap_null,
            gene_overlap_null,
            same_null,
        ) = result
        summaries.append(summary)
        region_table.to_csv(
            outdir / f"region_results_{label.replace('%', 'pct').lower()}.tsv",
            sep="\t",
            index=False,
        )
        shared_table.to_csv(
            outdir / f"shared_td_pairs_{label.replace('%', 'pct').lower()}.tsv",
            sep="\t",
            index=False,
        )
        gene_stratified_table.to_csv(
            outdir
            / f"gene_stratified_region_results_{label.replace('%', 'pct').lower()}.tsv",
            sep="\t",
            index=False,
        )
        if label == "10%":
            primary_outputs = (
                region_table,
                gene_stratified_table,
                shared_table,
                detection_table,
            )

    sensitivity = pd.DataFrame(summaries)
    sensitivity.to_csv(
        outdir / "threshold_sensitivity.tsv", sep="\t", index=False
    )

    if primary_outputs is None:
        raise RuntimeError("Primary 10% threshold output was not generated")
    (
        primary_regions,
        primary_gene_stratified,
        primary_shared,
        primary_detection,
    ) = primary_outputs
    primary_detection.to_csv(
        outdir / "mutual_detection_primary_10pct.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    make_plots(sensitivity, primary_regions, outdir)

    lines = [
        "Cross-species orthologous pseudogene TD analysis",
        f"Common pseudogene loci: {len(common_genes)}",
        f"Permutations per analysis: {args.permutations}",
        "",
        "Gene-level analysis:",
    ]
    for key, value in gene_summary.items():
        lines.append(f"  {key}: {value}")
    lines.extend(["", "Threshold sensitivity:", sensitivity.to_string(index=False)])
    (outdir / "analysis_summary.txt").write_text("\n".join(lines) + "\n")

    print(f"Wrote results to {outdir}")
    print(pd.DataFrame([gene_summary]).to_string(index=False))
    print(sensitivity.to_string(index=False))


if __name__ == "__main__":
    main()
