#!/usr/bin/env python3
"""19 — Accession Similarity Tables (IBD + IBS + Kinship) at 95-99% thresholds"""

import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipeline_config import *

import pandas as pd, numpy as np

os.makedirs(SIM_TABLE_DIR, exist_ok=True)

THRESHOLDS = [("99", 99), ("98", 98), ("97", 97), ("96", 96), ("95", 95)]

# ═══ PART A: IBD (PI_HAT / DST) ═══
print("=" * 60)
print(f"PART A: IBD Similarity ({CROP_NAME})")
print("=" * 60)

ibd_f = f"{KINSHIP_DIR}/{CROP_PREFIX}_ibd.genome"
ibd = pd.read_csv(ibd_f, sep=r"\s+")
ibd["Similarity_DST_pct"] = (ibd["DST"] * 100).round(4)
ibd_sorted = ibd.sort_values("DST", ascending=False)

print(f"  Total pairs: {len(ibd)}  DST range: {ibd['DST'].min():.4f} - {ibd['DST'].max():.4f}")

rows = []
for lbl, thr in THRESHOLDS:
    pairs = ibd_sorted[ibd_sorted["Similarity_DST_pct"] >= thr]
    out = pairs[["IID1","IID2","PI_HAT","DST","Similarity_DST_pct","Z0","Z1","Z2"]].copy()
    out.columns = ["Accession1","Accession2","PI_HAT","IBS_DST","Similarity_pct","Z0","Z1","Z2"]
    out.to_csv(f"{SIM_TABLE_DIR}/IBD_pairs_ge{lbl}pct.tsv", sep="\t", index=False)
    rows.append({"Threshold": f">={lbl}%", "Pairs": len(out)})
    print(f"  >= {lbl}%: {len(out)} pairs")

pd.DataFrame(rows).to_csv(f"{SIM_TABLE_DIR}/IBD_similarity_summary.tsv", sep="\t", index=False)

full = ibd_sorted[["IID1","IID2","PI_HAT","DST","Similarity_DST_pct","Z0","Z1","Z2"]].copy()
full.columns = ["Accession1","Accession2","PI_HAT","IBS_DST","Similarity_pct","Z0","Z1","Z2"]
full.to_csv(f"{SIM_TABLE_DIR}/IBD_all_pairs_sorted.tsv", sep="\t", index=False)

# ═══ PART B: IBS Distance Matrix ═══
print(f"\n{'='*60}\nPART B: IBS Distance Matrix\n{'='*60}")
mibs_f = f"{DISTANCE_DIR}/{CROP_PREFIX}_ibs_distance.mibs"
mibs_id = f"{DISTANCE_DIR}/{CROP_PREFIX}_ibs_distance.mibs.id"

if os.path.exists(mibs_f):
    mibs = pd.read_csv(mibs_f, sep=r"\s+", header=None)
    ids = pd.read_csv(mibs_id, sep=r"\s+", header=None)
    names = ids[1].tolist(); mibs.index = names; mibs.columns = names
    pairs = []
    for i in range(len(names)):
        for j in range(i+1, len(names)):
            pairs.append({"Accession1": names[i], "Accession2": names[j],
                          "IBS_Similarity": mibs.iloc[i,j], "Similarity_pct": round(mibs.iloc[i,j]*100, 4)})
    ibs_df = pd.DataFrame(pairs).sort_values("Similarity_pct", ascending=False)
    ibs_df.to_csv(f"{SIM_TABLE_DIR}/IBS_all_pairs_sorted.tsv", sep="\t", index=False)
    for lbl, thr in THRESHOLDS:
        p = ibs_df[ibs_df["Similarity_pct"] >= thr]
        p.to_csv(f"{SIM_TABLE_DIR}/IBS_pairs_ge{lbl}pct.tsv", sep="\t", index=False)
        print(f"  >= {lbl}%: {len(p)} pairs")

# ═══ PART C: Kinship Classification ═══
print(f"\n{'='*60}\nPART C: Kinship Coefficient\n{'='*60}")
rel_f = f"{KINSHIP_DIR}/{CROP_PREFIX}_kinship.rel"
rel_id = f"{KINSHIP_DIR}/{CROP_PREFIX}_kinship.rel.id"

if os.path.exists(rel_f):
    rel = pd.read_csv(rel_f, sep=r"\s+", header=None)
    rids = pd.read_csv(rel_id, sep=r"\s+", header=None)
    rn = rids[1].tolist(); rel.index = rn; rel.columns = rn
    kp = []
    for i in range(len(rn)):
        for j in range(i+1, len(rn)):
            kp.append({"Accession1": rn[i], "Accession2": rn[j], "Kinship": round(rel.iloc[i,j], 6)})
    kdf = pd.DataFrame(kp).sort_values("Kinship", ascending=False)

    def classify(k):
        if k >= 0.354: return "Identical/Self"
        elif k >= 0.177: return "1st-degree"
        elif k >= 0.0884: return "2nd-degree"
        elif k >= 0.0442: return "3rd-degree"
        return "Unrelated"

    kdf["Relationship"] = kdf["Kinship"].apply(classify)
    kdf.to_csv(f"{SIM_TABLE_DIR}/Kinship_all_pairs_classified.tsv", sep="\t", index=False)

    ks = kdf["Relationship"].value_counts().reset_index()
    ks.columns = ["Category", "Pairs"]
    ks.to_csv(f"{SIM_TABLE_DIR}/Kinship_relationship_summary.tsv", sep="\t", index=False)
    for _, r in ks.iterrows():
        print(f"  {r['Category']}: {r['Pairs']} pairs")

print(f"\nAll similarity tables saved to: {SIM_TABLE_DIR}/")
