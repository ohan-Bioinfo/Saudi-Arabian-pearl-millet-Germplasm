#!/usr/bin/env python3
"""Generate one phone-scannable QR barcode PNG per Millet accession.

QR payload encodes:
  crop | accession ID | scientific name | country | site | bank ID
  PANEL=150 | FP=<md5-8>  | G=<150-char IUPAC fingerprint>

Inputs:
  analysis-Local/04_DNA_Fingerprinting/millet_150_core_basepairs.csv
  analysis-Local/METADATA_CLEANED.csv

Output:
  fingerprint_output/barcode/<ID>_fingerprint_qr.png
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import qrcode

ROOT = Path(__file__).resolve().parents[1]
BP_CSV = ROOT / "04_DNA_Fingerprinting/millet_150_core_basepairs.csv"
META_CSV = ROOT / "data/passport_metadata.csv"
OUT_DIR = ROOT / "results/qr_barcodes"
PANEL_FOOTER = "150 Core SNP Fingerprint | Pearl Millet WGS"

IUPAC = {
    frozenset({"A"}): "A", frozenset({"C"}): "C",
    frozenset({"G"}): "G", frozenset({"T"}): "T",
    frozenset({"A", "G"}): "R", frozenset({"C", "T"}): "Y",
    frozenset({"G", "C"}): "S", frozenset({"A", "T"}): "W",
    frozenset({"G", "T"}): "K", frozenset({"A", "C"}): "M",
}


def encode_geno(value: object) -> str:
    if not isinstance(value, str):
        return "N"
    t = value.strip().upper().replace(".", "N")
    if "/" not in t:
        return "N"
    a, b = t.split("/", 1)
    if a == "N" or b == "N" or a == "" or b == "":
        return "N"
    return IUPAC.get(frozenset({a, b}), "N")


def md5_short(s: str) -> str:
    return hashlib.md5(s.encode()).hexdigest()[:8]


def render_qr_card(accession: str, payload: str, meta: dict, out_path: Path) -> None:
    qr = qrcode.QRCode(
        version=None,
        error_correction=qrcode.constants.ERROR_CORRECT_M,
        box_size=10,
        border=2,
    )
    qr.add_data(payload)
    qr.make(fit=True)
    qr_img = qr.make_image(fill_color="black", back_color="white").convert("RGB")

    fig = plt.figure(figsize=(5.2, 6.7), facecolor="white")
    ax_title = fig.add_axes([0, 0.86, 1, 0.13])
    ax_title.axis("off")
    ax_title.text(
        0.5, 0.78, accession,
        ha="center", va="center", fontsize=20, fontweight="bold",
        color="#111",
    )
    ax_title.text(
        0.5, 0.42, meta.get("species", ""),
        ha="center", va="center", fontsize=11, style="italic", color="#333",
    )
    ax_title.text(
        0.5, 0.10,
        f"Bank ID {meta.get('bank', '?')} | {meta.get('country', '?')} | {meta.get('site', '?')}",
        ha="center", va="center", fontsize=8.5, color="#444",
    )

    ax_qr = fig.add_axes([0.05, 0.13, 0.9, 0.72])
    ax_qr.imshow(qr_img)
    ax_qr.axis("off")

    ax_foot = fig.add_axes([0, 0.02, 1, 0.08])
    ax_foot.axis("off")
    ax_foot.text(
        0.5, 0.55, PANEL_FOOTER,
        ha="center", va="center", fontsize=8.5, color="#555",
    )
    ax_foot.text(
        0.5, 0.18, f"FP={meta.get('fp_id', '')}",
        ha="center", va="center", fontsize=7.5, color="#888",
    )

    fig.savefig(out_path, dpi=200, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    bp = pd.read_csv(BP_CSV)
    bp["Sample_ID"] = bp["Sample_ID"].astype(str).str.split("_").str[0]
    snp_cols = [c for c in bp.columns if c != "Sample_ID"]
    if len(snp_cols) != 150:
        print(f"WARNING: panel has {len(snp_cols)} SNPs (expected 150)")

    meta = pd.read_csv(META_CSV)
    meta.columns = [c.strip() for c in meta.columns]
    meta["Sample_ID"] = meta["Sample_ID"].astype(str).str.strip()
    meta = meta.set_index("Sample_ID")

    n = 0
    records = []
    for _, row in bp.iterrows():
        acc = row["Sample_ID"]
        iupac = "".join(encode_geno(row[c]) for c in snp_cols)
        fp_id = md5_short(iupac)

        m = meta.loc[acc] if acc in meta.index else None
        species = (m["Scientific Name"] if m is not None else "").strip() if m is not None else ""
        country = (m["Collection Country"] if m is not None else "").strip() if m is not None else ""
        site = (m["Collection Cite"] if m is not None else "").strip() if m is not None else ""
        place = (m["Place of collection"] if m is not None else "").strip() if m is not None else ""
        if site and place and place not in site:
            site = f"{site} / {place}"
        elif not site:
            site = place
        bank = (str(m["Accession Bank ID"]).strip() if m is not None else "")

        payload = (
            f"MILLET|{acc}|{species}|{country}|{site}|BANK={bank}|"
            f"PANEL=150|FP={fp_id}|G={iupac}"
        )
        out_path = OUT_DIR / f"{acc}_fingerprint_qr.png"
        render_qr_card(
            accession=acc,
            payload=payload,
            meta={
                "species": species,
                "country": country,
                "site": site,
                "bank": bank,
                "fp_id": fp_id,
            },
            out_path=out_path,
        )
        records.append({
            "Accession": acc,
            "Bank_ID": bank,
            "Species": species,
            "Country": country,
            "Site": site,
            "Fingerprint_IUPAC": iupac,
            "FP_ID": fp_id,
            "QR_Payload": payload,
        })
        n += 1

    pd.DataFrame(records).to_csv(OUT_DIR / "qr_barcode_index.csv", index=False)
    print(f"Wrote {n} QR barcodes + index to {OUT_DIR}")


if __name__ == "__main__":
    main()
