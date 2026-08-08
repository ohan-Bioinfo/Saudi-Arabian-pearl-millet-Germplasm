#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


BASE_DIR = Path("/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local")
METADATA_IN = BASE_DIR / "METADATA_CLEANED.csv"
ID_FILE = BASE_DIR / "03_Population_Genetics/distance/millet_ibs_distance.mibs.id"
ITER_DIR = BASE_DIR / "04_Visualizations/Iteration_02_MergedRegions_NoUnknown"
META_DIR = ITER_DIR / "metadata"


def clean_text(value):
    if pd.isna(value):
        return ""
    value = str(value).strip()
    if value.lower() in {"", "nan", "na", "none", "null"}:
        return ""
    return value


def normalize_region_name(region):
    key = clean_text(region).lower()
    mapping = {
        "al-qaseem": "Al-Qaseem",
        "riyadh": "Riyadh",
        "derah": "Derah",
        "jazan": "Jazan",
        "gizan": "Jazan",
        "aseer": "Aseer",
        "south": "South",
        "s.province": "Southern Province",
        "southern province": "Southern Province",
        "mecca": "Mecca",
        "al-taif": "Al-Taif",
        "medina": "Medina",
        "madinah": "Medina",
        "madina": "Medina",
        "western province": "Western Province",
        "al-raja' (bader)": "Al-Raja' (Bader)",
        "al-baha": "Al-Baha",
        "eastern province": "Eastern Province",
        "farm": "Unknown",
    }
    return mapping.get(key, clean_text(region))


def infer_region_from_place(place):
    text = clean_text(place).lower()
    if not text:
        return "Unknown"

    if any(token in text for token in [
        "jazan", "gizan", "damad", "southwestern", "mahayil",
        "qanuna", "reeth", "ad darb", "darb", "sabia", "nimas", "aseer"
    ]):
        return "Southern"
    if any(token in text for token in [
        "taif", "mecca", "makkah", "laith"
    ]):
        return "Mecca-Taif"
    if any(token in text for token in [
        "madina", "medina", "munawara", "western region",
        "baydhan", "sayah", "alhamanah"
    ]):
        return "Madinah-Western"
    if any(token in text for token in [
        "riyadh", "dilam", "hareeq", "derah"
    ]):
        return "Riyadh"
    if any(token in text for token in [
        "unaizah", "bakariah", "qawara", "qaseem", "qassim"
    ]):
        return "Al-Qaseem"
    if any(token in text for token in [
        "baha", "muqwa", "qununa", "shada", "قلوة", "الباحة"
    ]):
        return "Al-Baha"
    if any(token in text for token in [
        "ahsa", "hasaa", "eastern"
    ]):
        return "Eastern Province"
    return "Unknown"


def merge_region(region, place):
    normalized = normalize_region_name(region)

    if normalized in {"", "Unknown"}:
        inferred = infer_region_from_place(place)
        return inferred, ("inferred_from_place" if inferred != "Unknown" else "unknown_or_missing")

    if normalized in {"Aseer", "Jazan", "South", "Southern Province"}:
        return "Southern", "merged_from_collection_cite"
    if normalized in {"Mecca", "Al-Taif"}:
        return "Mecca-Taif", "merged_from_collection_cite"
    if normalized in {"Medina", "Western Province", "Al-Raja' (Bader)"}:
        return "Madinah-Western", "merged_from_collection_cite"
    if normalized == "Derah":
        return "Riyadh", "normalized_from_collection_cite"

    return normalized, "kept_from_collection_cite"


def main():
    META_DIR.mkdir(parents=True, exist_ok=True)

    ids = pd.read_csv(ID_FILE, sep="\t", header=None, names=["FID", "Sample_ID"])
    sample_order = ids["Sample_ID"].tolist()

    meta = pd.read_csv(METADATA_IN)
    meta["Sample_ID"] = meta["Sample_ID"].map(clean_text).str.replace(" ", "", regex=False)
    meta["Collection Cite"] = meta["Collection Cite"].map(clean_text)
    meta["Place of collection"] = meta["Place of collection"].map(clean_text)

    meta = meta[meta["Sample_ID"].isin(sample_order)].copy()
    meta["Original_Region"] = meta["Collection Cite"].map(normalize_region_name)

    merged = meta.apply(
        lambda row: merge_region(row["Collection Cite"], row["Place of collection"]),
        axis=1,
        result_type="expand",
    )
    meta["Merged_Region"] = merged[0]
    meta["Region_Assignment_Source"] = merged[1]
    meta["Include_In_Iteration"] = meta["Merged_Region"] != "Unknown"

    meta = meta.set_index("Sample_ID").reindex(sample_order).reset_index()
    meta["Original_Region"] = meta["Original_Region"].fillna("Unknown")
    meta["Merged_Region"] = meta["Merged_Region"].fillna("Unknown")
    meta["Region_Assignment_Source"] = meta["Region_Assignment_Source"].fillna("unknown_or_missing")
    meta["Include_In_Iteration"] = meta["Include_In_Iteration"].fillna(False)

    cols = [
        "Sample_ID",
        "Original_Region",
        "Merged_Region",
        "Region_Assignment_Source",
        "Place of collection",
        "Source or Donor Name",
        "Include_In_Iteration",
    ]
    out_meta = meta[cols].copy()
    out_meta.to_csv(META_DIR / "passport_region_merged.tsv", sep="\t", index=False)

    included = out_meta[out_meta["Include_In_Iteration"]].copy()
    excluded = out_meta[~out_meta["Include_In_Iteration"]].copy()

    summary = (
        included.groupby("Merged_Region", dropna=False)
        .size()
        .reset_index(name="Sample_Count")
        .sort_values(["Sample_Count", "Merged_Region"], ascending=[False, True])
    )
    summary.to_csv(META_DIR / "region_merge_summary.tsv", sep="\t", index=False)
    excluded.to_csv(META_DIR / "excluded_samples.tsv", sep="\t", index=False)

    print("Wrote:", META_DIR / "passport_region_merged.tsv")
    print("Wrote:", META_DIR / "region_merge_summary.tsv")
    print("Wrote:", META_DIR / "excluded_samples.tsv")
    print(f"Included samples: {len(included)}")
    print(f"Excluded samples: {len(excluded)}")
    if not excluded.empty:
        print("Excluded IDs:", ", ".join(excluded["Sample_ID"].tolist()))


if __name__ == "__main__":
    main()
