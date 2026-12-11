#!/usr/bin/env python3
"""Cross-species conservation of temporally dynamic pseudogenes."""

from __future__ import annotations

import argparse
from pathlib import Path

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


def main() -> None:
    args = parse_args()
    root = args.root.resolve()
    outdir = args.outdir
    if not outdir.is_absolute():
        outdir = root / outdir
    outdir.mkdir(parents=True, exist_ok=True)

    inputs = read_inputs(root)
    common_genes, _, _, human_td, macaque_td = validate_and_prepare(*inputs)
    gene_summary = gene_level_analysis(common_genes, human_td, macaque_td)
    pd.DataFrame([gene_summary]).to_csv(
        outdir / "gene_level_summary.tsv", sep="\t", index=False
    )

    lines = [
        "Cross-species orthologous pseudogene TD analysis",
        f"Common pseudogene loci: {len(common_genes)}",
        "",
        "Gene-level analysis:",
    ]
    for key, value in gene_summary.items():
        lines.append(f"  {key}: {value}")
    (outdir / "analysis_summary.txt").write_text("\n".join(lines) + "\n")

    print(f"Wrote results to {outdir}")
    print(pd.DataFrame([gene_summary]).to_string(index=False))


if __name__ == "__main__":
    main()
