#!/usr/bin/env python3
"""Generate publication-ready Excel workbook for Millet-57 analysis."""

import csv
import os
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, Border, Side, PatternFill, numbers
from openpyxl.utils import get_column_letter

BASE = "/home/emz/Storage/Data/Plant/SEEd/Data/Raw-Data/WGS/Last-Batch-Output/Millet-57/analysis-Local"
OUT = os.path.join(BASE, "tables", "Millet-57_Analysis_Tables.xlsx")

wb = Workbook()

# ── Style helpers ──
header_font = Font(bold=True, size=11, color="FFFFFF")
header_fill = PatternFill(start_color="2F5496", end_color="2F5496", fill_type="solid")
subheader_fill = PatternFill(start_color="D6E4F0", end_color="D6E4F0", fill_type="solid")
subheader_font = Font(bold=True, size=11)
thin_border = Border(
    left=Side(style="thin"), right=Side(style="thin"),
    top=Side(style="thin"), bottom=Side(style="thin")
)
num_fmt_4 = "0.0000"
num_fmt_2 = "0.00"
num_fmt_6 = "0.000000"
pct_fmt = "0.00%"


def style_header(ws, row=1, ncols=None):
    if ncols is None:
        ncols = ws.max_column
    for col in range(1, ncols + 1):
        cell = ws.cell(row=row, column=col)
        cell.font = header_font
        cell.fill = header_fill
        cell.alignment = Alignment(horizontal="center", wrap_text=True)
        cell.border = thin_border


def style_cells(ws, start_row=2, ncols=None):
    if ncols is None:
        ncols = ws.max_column
    for row in ws.iter_rows(min_row=start_row, max_row=ws.max_row, max_col=ncols):
        for cell in row:
            cell.border = thin_border
            cell.alignment = Alignment(horizontal="center")


def auto_width(ws, min_w=10, max_w=30):
    for col_cells in ws.columns:
        lengths = []
        for cell in col_cells:
            if cell.value is not None:
                lengths.append(len(str(cell.value)))
        if lengths:
            w = min(max(max(lengths) + 2, min_w), max_w)
            ws.column_dimensions[get_column_letter(col_cells[0].column)].width = w


def to_num(v):
    """Convert string to int or float if possible."""
    try:
        return int(v)
    except (ValueError, TypeError):
        pass
    try:
        return float(v)
    except (ValueError, TypeError):
        return v


# ═══════════════════════════════════════════════════════════════
# Sheet 1: Raw VCF Summary
# ═══════════════════════════════════════════════════════════════
ws = wb.active
ws.title = "1. Raw VCF Summary"

ws.append(["Metric", "Value"])
style_header(ws)

with open(os.path.join(BASE, "01_Summary_Stats/raw_summary_numbers.txt")) as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) >= 4 and parts[0] == "SN":
            label = parts[2].rstrip(":")
            val = to_num(parts[3])
            ws.append([label, val])

# Add Ts/Tv
with open(os.path.join(BASE, "01_Summary_Stats/raw_tstv_summary.txt")) as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) >= 5 and parts[0] == "TSTV":
            ws.append(["Transitions", int(parts[2])])
            ws.append(["Transversions", int(parts[3])])
            ws.append(["Ts/Tv ratio", float(parts[4])])

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 2: QC Filtering Report
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("2. QC Filtering")

ws.append(["Step", "Description", "Details"])
style_header(ws)

with open(os.path.join(BASE, "tables/Table_QC_Filtering_Report.tsv")) as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    for row in reader:
        if not row or row[0] == "Step":
            continue
        if len(row) == 2:
            ws.append([row[0], to_num(row[1]), ""])
        elif len(row) >= 3:
            ws.append([row[0], row[1], row[2]])
        else:
            ws.append(row)

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 3: Per-Sample Missing Data
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("3. Sample Missing Rate")

ws.append(["Sample_ID", "N_Missing", "N_Genotyped", "F_Missing", "F_Missing_pct"])
style_header(ws)

with open(os.path.join(BASE, "tables/millet_missing.imiss")) as f:
    next(f)  # skip header
    for line in f:
        parts = line.split()
        if len(parts) >= 6:
            sid = parts[1]
            n_miss = int(parts[3])
            n_geno = int(parts[4])
            f_miss = float(parts[5])
            ws.append([sid, n_miss, n_geno, f_miss, f_miss])

for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=4, max_col=4):
    for cell in row:
        cell.number_format = num_fmt_4
for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=5, max_col=5):
    for cell in row:
        cell.number_format = pct_fmt

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 4: Genetic Diversity Summary
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("4. Diversity Summary")

ws.append(["Parameter", "Mean", "Median", "Minimum", "Maximum", "Std_Dev"])
style_header(ws)

with open(os.path.join(BASE, "tables/Table_Genetic_Diversity_Summary.tsv")) as f:
    reader = csv.reader(f, delimiter="\t")
    next(reader)  # skip header
    for row in reader:
        ws.append([row[0]] + [to_num(x) for x in row[1:]])

for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=2, max_col=6):
    for cell in row:
        if isinstance(cell.value, float):
            cell.number_format = num_fmt_6

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 5: PCA
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("5. PCA")

# First: eigenvalues and variance explained
eigenvals = []
with open(os.path.join(BASE, "03_Population_Genetics/pca/millet_pca.eigenval")) as f:
    for line in f:
        eigenvals.append(float(line.strip()))
total = sum(eigenvals)
var_explained = [e / total * 100 for e in eigenvals]

ws.append(["PC", "Eigenvalue", "Variance_Explained_%", "Cumulative_%"])
style_header(ws)
cum = 0
for i, (ev, ve) in enumerate(zip(eigenvals, var_explained), 1):
    cum += ve
    ws.append([f"PC{i}", ev, ve, cum])

for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=2, max_col=4):
    for cell in row:
        if isinstance(cell.value, float):
            cell.number_format = num_fmt_4

# Blank row then eigenvectors
r = ws.max_row + 2
ws.cell(row=r, column=1, value="Sample_ID")
for i in range(1, 11):
    ws.cell(row=r, column=i + 1, value=f"PC{i}")
for col in range(1, 12):
    cell = ws.cell(row=r, column=col)
    cell.font = header_font
    cell.fill = header_fill
    cell.alignment = Alignment(horizontal="center")
    cell.border = thin_border

with open(os.path.join(BASE, "03_Population_Genetics/pca/millet_pca.eigenvec")) as f:
    next(f)  # skip header
    for line in f:
        parts = line.split()
        r += 1
        ws.cell(row=r, column=1, value=parts[1])
        for i, v in enumerate(parts[2:12], 2):
            c = ws.cell(row=r, column=i, value=float(v))
            c.number_format = num_fmt_6
            c.border = thin_border
            c.alignment = Alignment(horizontal="center")
        ws.cell(row=r, column=1).border = thin_border
        ws.cell(row=r, column=1).alignment = Alignment(horizontal="center")

auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 6: ADMIXTURE
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("6. ADMIXTURE")

# CV errors
ws.append(["K", "CV_Error", "Optimal"])
style_header(ws)

cv_errors = {}
with open(os.path.join(BASE, "03_Population_Genetics/admixture/CV_errors_summary.txt")) as f:
    for line in f:
        # log2.out:CV error (K=2): 0.53051
        parts = line.strip().split(":")
        if len(parts) >= 3:
            k_part = parts[1]  # CV error (K=2)
            k = int(k_part.split("=")[1].rstrip(")"))
            cv = float(parts[2].strip())
            cv_errors[k] = cv

best_k = min(cv_errors, key=cv_errors.get)
for k in sorted(cv_errors):
    opt = "Yes" if k == best_k else ""
    ws.append([k, cv_errors[k], opt])

for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=2, max_col=2):
    for cell in row:
        cell.number_format = "0.00000"

# Blank row, then K=2 cluster assignments
r = ws.max_row + 2

# Read sample order from .fam
samples = []
with open(os.path.join(BASE, "02_QC_Filtering/millet_filtered.fam")) as f:
    for line in f:
        samples.append(line.split()[1])

ws.cell(row=r, column=1, value="Sample_ID")
ws.cell(row=r, column=2, value="Cluster_1")
ws.cell(row=r, column=3, value="Cluster_2")
ws.cell(row=r, column=4, value="Assigned_Cluster")
for col in range(1, 5):
    cell = ws.cell(row=r, column=col)
    cell.font = header_font
    cell.fill = header_fill
    cell.alignment = Alignment(horizontal="center")
    cell.border = thin_border

q_vals = []
with open(os.path.join(BASE, "03_Population_Genetics/admixture/millet_filtered.2.Q")) as f:
    for line in f:
        parts = line.strip().split()
        q_vals.append((float(parts[0]), float(parts[1])))

for sid, (q1, q2) in zip(samples, q_vals):
    r += 1
    ws.cell(row=r, column=1, value=sid).border = thin_border
    c1 = ws.cell(row=r, column=2, value=q1)
    c1.number_format = num_fmt_6
    c1.border = thin_border
    c2 = ws.cell(row=r, column=3, value=q2)
    c2.number_format = num_fmt_6
    c2.border = thin_border
    assigned = "Cluster_1" if q1 > q2 else "Cluster_2"
    c3 = ws.cell(row=r, column=4, value=assigned)
    c3.border = thin_border
    for col in range(1, 5):
        ws.cell(row=r, column=col).alignment = Alignment(horizontal="center")

style_cells(ws, start_row=2)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 7: IBD (all pairs)
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("7. IBD All Pairs")

with open(os.path.join(BASE, "tables/similarity/IBD_all_pairs_sorted.tsv")) as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    ws.append(header)
    style_header(ws)
    for row in reader:
        ws.append([row[0], row[1]] + [to_num(x) for x in row[2:]])

for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=3, max_col=ws.max_column):
    for cell in row:
        if isinstance(cell.value, float):
            cell.number_format = num_fmt_4

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 8: IBS (all pairs)
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("8. IBS All Pairs")

with open(os.path.join(BASE, "tables/similarity/IBS_all_pairs_sorted.tsv")) as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    ws.append(header)
    style_header(ws)
    for row in reader:
        ws.append([row[0], row[1]] + [to_num(x) for x in row[2:]])

for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=3, max_col=ws.max_column):
    for cell in row:
        if isinstance(cell.value, float):
            cell.number_format = num_fmt_4

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 9: Kinship (all pairs classified)
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("9. Kinship Classified")

with open(os.path.join(BASE, "tables/similarity/Kinship_all_pairs_classified.tsv")) as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    ws.append(header)
    style_header(ws)
    for row in reader:
        ws.append([row[0], row[1], to_num(row[2]), row[3]])

for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=3, max_col=3):
    for cell in row:
        if isinstance(cell.value, float):
            cell.number_format = num_fmt_4

# Color-code relationships
rel_colors = {
    "Identical/Self": "FF9999",
    "1st-degree": "FFD699",
    "2nd-degree": "FFFFB3",
    "3rd-degree": "D6F5D6",
    "Unrelated": "FFFFFF",
}
for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=4, max_col=4):
    for cell in row:
        if cell.value in rel_colors:
            cell.fill = PatternFill(start_color=rel_colors[cell.value],
                                    end_color=rel_colors[cell.value], fill_type="solid")

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 10: Kinship Summary
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("10. Kinship Summary")

ws.append(["Relationship Category", "Number of Pairs"])
style_header(ws)

with open(os.path.join(BASE, "tables/similarity/Kinship_relationship_summary.tsv")) as f:
    reader = csv.reader(f, delimiter="\t")
    next(reader)
    for row in reader:
        ws.append([row[0], int(row[1])])

# Add total
total_pairs = 0
for r in range(2, ws.max_row + 1):
    v = ws.cell(row=r, column=2).value
    if isinstance(v, int):
        total_pairs += v
ws.append(["TOTAL", total_pairs])
ws.cell(row=ws.max_row, column=1).font = Font(bold=True)
ws.cell(row=ws.max_row, column=2).font = Font(bold=True)

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 11: 150 Core SNP Fingerprint
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("11. Core SNP Genotypes")

with open(os.path.join(BASE, "tables/Table_150_Core_SNP_Genotypes.csv")) as f:
    reader = csv.reader(f)
    for i, row in enumerate(reader):
        ws.append(row)
        if i == 0:
            style_header(ws, ncols=len(row))

style_cells(ws)
# Fingerprint table is wide — adjust
for col_cells in ws.columns:
    col_letter = get_column_letter(col_cells[0].column)
    if col_cells[0].column == 1:
        ws.column_dimensions[col_letter].width = 12
    else:
        ws.column_dimensions[col_letter].width = 14

# ═══════════════════════════════════════════════════════════════
# Sheet 12: Pre-QC Sample Missing (all 51) + Removed Samples
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("12. Pre-QC Sample Missing")

removed_ids = {"PM10", "PM22"}
ws.append(["Sample_ID", "N_Missing", "N_Genotyped", "F_Missing", "F_Missing_pct", "QC_Status"])
style_header(ws)

with open(os.path.join(BASE, "tables/millet_raw_missing.imiss")) as f:
    next(f)
    for line in f:
        parts = line.split()
        if len(parts) >= 6:
            sid = parts[1]
            n_miss = int(parts[3])
            n_geno = int(parts[4])
            f_m = float(parts[5])
            status = "REMOVED (>20% missing)" if sid in removed_ids else "Passed"
            ws.append([sid, n_miss, n_geno, f_m, f_m, status])

for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=4, max_col=4):
    for cell in row:
        cell.number_format = num_fmt_4
for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=5, max_col=5):
    for cell in row:
        cell.number_format = pct_fmt

# Highlight removed samples
removed_fill = PatternFill(start_color="FFCDD2", end_color="FFCDD2", fill_type="solid")
for row in ws.iter_rows(min_row=2, max_row=ws.max_row, min_col=1, max_col=6):
    if row[5].value and "REMOVED" in str(row[5].value):
        for cell in row:
            cell.fill = removed_fill

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Sheet 13: SNP Density per 1 MB
# ═══════════════════════════════════════════════════════════════
ws = wb.create_sheet("13. SNP Density 1MB")

with open(os.path.join(BASE, "tables/Table_SNP_Density_1MB.tsv")) as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    ws.append(header)
    style_header(ws)
    for row in reader:
        ws.append([to_num(x) for x in row])

style_cells(ws)
auto_width(ws)

# ═══════════════════════════════════════════════════════════════
# Save
# ═══════════════════════════════════════════════════════════════
wb.save(OUT)
print(f"Excel workbook saved to: {OUT}")
print(f"Sheets: {wb.sheetnames}")
