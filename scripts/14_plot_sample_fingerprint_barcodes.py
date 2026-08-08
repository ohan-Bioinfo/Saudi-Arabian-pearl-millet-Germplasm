#!/usr/bin/env python3
"""Generate one DNA fingerprint barcode figure per sample from a genotype CSV."""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd


GENOTYPE_COLORS = {
    "./.": "#D9D9D9",
    "A/A": "#1F4E79",
    "C/C": "#B22222",
    "G/G": "#228B22",
    "T/T": "#C69214",
    "A/C": "#FF7F0E",
    "A/G": "#6A3D9A",
    "A/T": "#E377C2",
    "C/G": "#17A589",
    "C/T": "#8C564B",
    "G/T": "#2CA9BC",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create one barcode-style fingerprint figure per accession."
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Path to fingerprint genotype CSV with Accession and SNP_* columns.",
    )
    parser.add_argument(
        "--output-dir",
        help="Directory for barcode figures. Defaults to <input_dir>/sample_barcode_figures.",
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=300,
        help="Output DPI for PNG files.",
    )
    parser.add_argument(
        "--label-step",
        type=int,
        default=10,
        help="Show every Nth SNP label on the x-axis.",
    )
    return parser.parse_args()


def normalize_genotype(value: object) -> str:
    if pd.isna(value):
        return "./."

    text = str(value).strip().upper()
    if text in {"", ".", "./.", "N/N", "NA", "NAN"}:
        return "./."

    if "/" not in text:
        return "./."

    left, right = text.split("/", 1)
    if left in {".", "N", ""} or right in {".", "N", ""}:
        return "./."

    alleles = sorted([left, right])
    normalized = f"{alleles[0]}/{alleles[1]}"
    return normalized if normalized in GENOTYPE_COLORS else "./."


def build_palette(df: pd.DataFrame) -> tuple[pd.DataFrame, ListedColormap, dict[str, int]]:
    normalized = df.apply(lambda col: col.map(normalize_genotype))
    categories = ["./."] + [g for g in GENOTYPE_COLORS if g != "./."]
    genotype_to_code = {genotype: idx for idx, genotype in enumerate(categories)}
    numeric = normalized.apply(lambda col: col.map(genotype_to_code).astype(int))
    cmap = ListedColormap([GENOTYPE_COLORS[g] for g in categories])
    return numeric, cmap, genotype_to_code


def make_xticklabels(columns: list[str], label_step: int) -> list[str]:
    labels = []
    step = max(label_step, 1)
    for idx, col in enumerate(columns):
        labels.append(col if idx % step == 0 else "")
    return labels


def save_sample_barcode(
    accession: str,
    sample_codes: np.ndarray,
    snp_columns: list[str],
    cmap: ListedColormap,
    code_to_genotype: dict[int, str],
    output_path: Path,
    dpi: int,
    label_step: int,
) -> None:
    n_snps = len(snp_columns)
    fig_width = max(12, n_snps * 0.13)
    fig_height = 3.2

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    ax.imshow(
        sample_codes[np.newaxis, :],
        aspect="auto",
        interpolation="nearest",
        cmap=cmap,
        vmin=0,
        vmax=len(code_to_genotype) - 1,
    )

    ax.set_yticks([])
    ax.set_xticks(range(n_snps))
    ax.set_xticklabels(
        make_xticklabels(snp_columns, label_step),
        rotation=90,
        fontsize=6,
        fontfamily="DejaVu Sans",
    )
    ax.set_xlabel("Fingerprint SNP markers", fontsize=10, fontweight="bold")
    ax.set_title(
        f"DNA Fingerprint Barcode: {accession}",
        fontsize=12,
        fontweight="bold",
        pad=12,
    )

    ax.set_xticks(np.arange(-0.5, n_snps, 1), minor=True)
    ax.grid(which="minor", axis="x", color="white", linewidth=0.35, alpha=0.8)
    ax.tick_params(which="minor", bottom=False)
    for spine in ax.spines.values():
        spine.set_linewidth(0.6)
        spine.set_color("#666666")

    present_codes = [int(code) for code in sample_codes.tolist()]
    present_genotypes = []
    for code in sorted(set(present_codes)):
        genotype = code_to_genotype[code]
        present_genotypes.append(
            mpatches.Patch(
                facecolor=GENOTYPE_COLORS[genotype],
                edgecolor="#444444",
                linewidth=0.5,
                label=genotype,
            )
        )

    missing_count = sum(1 for code in present_codes if code_to_genotype[code] == "./.")
    summary_text = f"SNPs: {n_snps}   Missing: {missing_count}"
    fig.text(0.01, 0.98, summary_text, ha="left", va="top", fontsize=9)

    ncols = min(6, max(1, math.ceil(len(present_genotypes) / 2)))
    fig.legend(
        handles=present_genotypes,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.02),
        ncol=ncols,
        frameon=False,
        fontsize=8,
    )

    plt.tight_layout(rect=[0, 0.08, 1, 0.93])
    fig.savefig(output_path, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    input_path = Path(args.input).expanduser().resolve()
    output_dir = (
        Path(args.output_dir).expanduser().resolve()
        if args.output_dir
        else input_path.parent / "sample_barcode_figures"
    )
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path)
    if "Accession" not in df.columns:
        raise ValueError("Input CSV must contain an 'Accession' column.")

    snp_columns = [col for col in df.columns if col.startswith("SNP_")]
    snp_columns.sort(key=lambda name: int(name.split("_")[1]))
    if not snp_columns:
        raise ValueError("Input CSV does not contain any SNP_* columns.")

    df = df.set_index("Accession")[snp_columns]
    numeric_df, cmap, genotype_to_code = build_palette(df)
    code_to_genotype = {code: genotype for genotype, code in genotype_to_code.items()}

    written = 0
    for accession, row in numeric_df.iterrows():
        output_path = output_dir / f"{accession}_fingerprint_barcode.png"
        save_sample_barcode(
            accession=str(accession),
            sample_codes=row.to_numpy(dtype=int),
            snp_columns=snp_columns,
            cmap=cmap,
            code_to_genotype=code_to_genotype,
            output_path=output_path,
            dpi=args.dpi,
            label_step=args.label_step,
        )
        written += 1

    print(f"Wrote {written} barcode figures to {output_dir}")


if __name__ == "__main__":
    main()
