# GO Enrichment Bubble Plot Visualizer
A Python script for visualizing Gene Ontology (GO) enrichment results from REVIGO or fungi-DB or similar platform output as a bubble plot. It combines upregulated and downregulated GO terms across all three ontologies:
Biological Process (BP), Molecular Function (MF), and Cellular Component (CC) — into a single, clearly divided figure exported as a high-resolution TIFF.


# Overview
This script reads GO enrichment output files (e.g., from REVIGO or FungiDB or similar tools), merges them into a unified table, and renders a dual-section bubble plot where:

Bubble position (X-axis) represents the GO ontology category (BP, MF, CC) \
Bubble size represents the number of genes associated with the term (Result_count) \
Bubble color represents statistical significance (-log10 of Benjamini-corrected FDR) \
Upper section (yellow background) shows Upregulated GO terms \
Lower section (red background) shows Downregulated GO terms

The figure is saved as a 1200 DPI TIFF suitable for journal submission.

# Requirments
Python version \
Python 3.7 or higher \
Libraries \
```python
pip install pandas matplotlib numpy
```

Input Files \
The script expects 6 TSV files — one per ontology per regulation direction: \
Biological-Process-Upregulated.tsv \
Molecular-Function-Upregulated.tsv \
Cellular-Component-Upregulated.tsv \
Biological-Process-Downregulated.tsv \
Molecular-Function-Downregulated.tsv \
Cellular-Component-Downregulated.tsv \
Each TSV file must contain at minimum these columns: \
Name > GO term name/description \
Benjamini > Benjamini-Hochberg FDR-adjusted p-value \
Result_count > Number of genes associated with the GO term


# Pipeline
Read input files > 
Annotate — adds Category and Regulation columns to each table > 
Merge — combines all 6 tables into one unified DataFrame > 
Clean — coerces numeric columns, drops bad rows, computes -log10(FDR) > 
Split — separates upregulated and downregulated rows > 
Build figure — sets dynamic height, background shading, and divider line > 
Scatter plot — draws bubbles with size = gene count and color = significance > 
Legends & labels — adds colorbar, bubble size legend, GO term axis labels → saves as TIFF


# Python code for bubble plot

```python
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# ============================================================
# 1. Function to annotate GO tables
# ============================================================
def annotate(df, category, regulation):
    df["Category"] = category
    df["Regulation"] = regulation
    return df


# ============================================================
# 2. Read GO enrichment files
# ============================================================
# -------- Upregulated --------
bp_up = pd.read_csv("path to Biologoical-process-UP.tsv", sep="\t")
mf_up = pd.read_csv("path to Molecular-function-UP.tsv", sep="\t")
cc_up = pd.read_csv("path to Cellular-component-UP.tsv", sep="\t")

# -------- Downregulated --------
bp_down = pd.read_csv("path to Biologoical-process-DOWN.tsv", sep="\t")
mf_down = pd.read_csv("path to Molecular-function-DOWN.tsv", sep="\t")
cc_down = pd.read_csv("path to Cellular-component-DOWN.tsv", sep="\t")


# ============================================================
# 3. Annotate each table with Category and Regulation
# ============================================================
bp_up   = annotate(bp_up,   "Biological Process", "Upregulated")
mf_up   = annotate(mf_up,   "Molecular Function", "Upregulated")
cc_up   = annotate(cc_up,   "Cellular Component", "Upregulated")

bp_down = annotate(bp_down, "Biological Process", "Downregulated")
mf_down = annotate(mf_down, "Molecular Function", "Downregulated")
cc_down = annotate(cc_down, "Cellular Component", "Downregulated")


# ============================================================
# 4. Merge all GO results into one table
# ============================================================
go_all = pd.concat(
    [bp_up, mf_up, cc_up, bp_down, mf_down],
    ignore_index=True
)


# -----------------------------
# 4. Clean numeric columns
# -----------------------------
go_all["Benjamini"] = pd.to_numeric(go_all["Benjamini"], errors="coerce")
go_all["Result_count"] = pd.to_numeric(go_all["Result_count"], errors="coerce")

go_all = go_all.dropna(subset=["Benjamini", "Result_count"])
go_all = go_all[go_all["Benjamini"] > 0]

go_all["minus_log10_FDR"] = -np.log10(go_all["Benjamini"])

# -----------------------------
# 5. Split Up / Down
# -----------------------------
up = go_all[go_all["Regulation"] == "Upregulated"].copy()
down = go_all[go_all["Regulation"] == "Downregulated"].copy()

# -----------------------------
# 6. Dynamic figure height (KEY FIX)
# -----------------------------
n_up = len(up)
n_down = len(down)
n_total = n_up + n_down

height_per_term = 0.5
fig_height = max(4, n_total * height_per_term)

fig, ax = plt.subplots(figsize=(10, fig_height))

# -----------------------------
# 7. Assign compact Y positions
# -----------------------------
up["y_pos"] = np.arange(n_up)[::-1]
down["y_pos"] = -np.arange(1, n_down + 1)

divider_y = -0.5

ax.set_ylim(
    down["y_pos"].min() - 0.5,
    up["y_pos"].max() + 0.5
)

ax.margins(y=0)

# -----------------------------
# 8. Background shading (FULL sections)
# -----------------------------
ax.axhspan(
    divider_y, up["y_pos"].max() + 0.5,
    color="#fff3b0", alpha=0.5, zorder=0
)

ax.axhspan(
    down["y_pos"].min() - 0.5, divider_y,
    color="#ffd6d6", alpha=0.5, zorder=0
)

# -----------------------------
# 9. Scatter plots
# -----------------------------
sc = ax.scatter(
    up["Category"], up["y_pos"],
    s=up["Result_count"] * 10,
    c=up["minus_log10_FDR"],
    cmap="viridis",
    edgecolor="black",
    zorder=2
)

ax.scatter(
    down["Category"], down["y_pos"],
    s=down["Result_count"] * 10,
    c=down["minus_log10_FDR"],
    cmap="viridis",
    edgecolor="black",
    zorder=2
)

# -----------------------------
# 10. Divider line (grey dashed)
# -----------------------------
ax.axhline(
    divider_y,
    color="grey",
    linestyle="--",
    linewidth=1.2,
    zorder=3
)

# -----------------------------
# 11. Section labels (right corner, subtle)
# -----------------------------
ax.text(
    0.98, 0.97, "Upregulated",
    transform=ax.transAxes,
    ha="right", va="top",
    fontsize=11, color="dimgray"
)

ax.text(
    0.98, 0.36, "Downregulated",
    transform=ax.transAxes,
    ha="right", va="top",
    fontsize=11, color="dimgray"
)


# -----------------------------
# 12. Y-axis labels
# -----------------------------
ax.set_yticks(
    list(up["y_pos"]) + list(down["y_pos"])
)
ax.set_yticklabels(
    list(up["Name"]) + list(down["Name"])
)

# -----------------------------
# 13. Axis labels & title
# -----------------------------
ax.set_ylabel("GO Term")
ax.set_title("GO Enrichment bubble", fontweight="bold")

# -----------------------------
# 14. Colorbar
# -----------------------------
cbar = plt.colorbar(sc, ax=ax)
cbar.set_label("-log10(Benjamini FDR)")

# -----------------------------
# 15. Bubble size legend (gene count)
#    placed relative to colorbar
# -----------------------------
size_legend_vals = [15, 30, 50]
size_scale = 10   # MUST match scatter scaling

# Get colorbar position (figure coordinates)
cbar_pos = cbar.ax.get_position()

# Place legend slightly to the right of colorbar
legend_x = cbar_pos.x1 + 0.01
legend_y_start = cbar_pos.y1 - 0.08

for i, val in enumerate(size_legend_vals):
    ax.scatter(
        [legend_x],
        [legend_y_start - i * 0.05],
        s=val * size_scale,
        color="lightgray",
        edgecolor="black",
        transform=fig.transFigure,
        clip_on=False
    )
    fig.text(
        legend_x + 0.02,
        legend_y_start - i * 0.05,
        f"{val}",
        va="center",
        fontsize=8
    )

fig.text(
    legend_x - 0.03,
    legend_y_start + 0.05,
    "Gene count",
    fontsize=9,
    color="dimgray"
)
# -----------------------------
# 15. Save & show
# -----------------------------
plt.savefig("path to output.tiff", dpi=1200, format="tiff", bbox_inches="tight")

plt.show()
```
