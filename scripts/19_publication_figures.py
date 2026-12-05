import shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# --------------------------------------------------
# DIRECTORIES AND GENERAL SETTINGS
# --------------------------------------------------

tables = Path("results/tables")
figures = Path("results/figures")
figures.mkdir(parents=True, exist_ok=True)

genes = ["BRCA1", "EGFR", "ERBB2", "TP53"]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 13,
    "axes.labelsize": 11,
    "figure.dpi": 150,
    "savefig.dpi": 600,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})


def save_figure(fig, filename):
    fig.savefig(
        figures / f"{filename}.png",
        dpi=600,
        bbox_inches="tight"
    )
    fig.savefig(
        figures / f"{filename}.pdf",
        bbox_inches="tight"
    )
    plt.close(fig)


# --------------------------------------------------
# PRESERVE ORIGINAL NETWORK AS SUPPLEMENTARY FIGURE
# --------------------------------------------------

original_png = figures / "Fig1_comprehensive_conservative_network.png"
original_pdf = figures / "Fig1_comprehensive_conservative_network.pdf"

supp_png = figures / "FigS1_comprehensive_conservative_network.png"
supp_pdf = figures / "FigS1_comprehensive_conservative_network.pdf"

if not supp_png.exists() and original_png.exists():
    shutil.copy2(original_png, supp_png)

if not supp_pdf.exists() and original_pdf.exists():
    shutil.copy2(original_pdf, supp_pdf)

print("Original network visualization preserved as Supplementary Figure S1.")


# --------------------------------------------------
# FIGURE 1: GENE-WISE DRUG ASSOCIATION COUNTS
# --------------------------------------------------

degree_data = pd.read_csv(
    tables / "network_gene_centrality.csv"
)

pivot = degree_data.pivot(
    index="Gene",
    columns="Network",
    values="Drug_Associations"
).reindex(genes)

x = np.arange(len(genes))
width = 0.36

fig, ax = plt.subplots(figsize=(9, 6))

bars1 = ax.bar(
    x - width / 2,
    pivot["comprehensive"],
    width,
    label="Comprehensive"
)

bars2 = ax.bar(
    x + width / 2,
    pivot["conservative"],
    width,
    label="Conservative"
)

ax.bar_label(bars1, padding=3, fontsize=9)
ax.bar_label(bars2, padding=3, fontsize=9)

ax.set_xticks(x)
ax.set_xticklabels(genes)
ax.set_ylabel("Number of drug associations")
ax.set_xlabel("Cancer-associated gene")
ax.set_title("Gene-wise Drug Association Counts")

ax.set_ylim(0, 540)
ax.legend(frameon=False)

ax.spines[["top", "right"]].set_visible(False)

plt.tight_layout()
save_figure(fig, "Fig1_gene_drug_association_counts")


# --------------------------------------------------
# FIGURE 2: JACCARD SIMILARITY HEATMAPS
# --------------------------------------------------

jaccard = pd.read_csv(
    tables / "network_jaccard_similarity.csv"
)

for network in ["comprehensive", "conservative"]:

    subset = jaccard[
        jaccard["Network"] == network
    ]

    matrix = pd.DataFrame(
        np.eye(4),
        index=genes,
        columns=genes
    )

    for _, row in subset.iterrows():
        g1 = row["Gene_1"]
        g2 = row["Gene_2"]
        value = row["Jaccard_Similarity"]

        matrix.loc[g1, g2] = value
        matrix.loc[g2, g1] = value

    fig, ax = plt.subplots(figsize=(7, 6))

    masked_matrix = np.ma.masked_where(
        np.eye(4, dtype=bool),
        matrix.values
    )

    im = ax.imshow(
        masked_matrix,
        vmin=0,
        vmax=0.22,
        cmap="viridis"
    )

    ax.set_xticks(range(4))
    ax.set_yticks(range(4))
    ax.set_xticklabels(genes)
    ax.set_yticklabels(genes)

    ax.set_title(
        f"Pairwise Drug-Set Similarity\n"
        f"{network.capitalize()} Network"
    )

    for i in range(4):
        for j in range(4):

            if i == j:
                continue

            value = matrix.iloc[i, j]

            ax.text(
                j, i,
                f"{value:.3f}",
                ha="center",
                va="center",
                fontsize=10,
                color="white" if value > 0.11 else "black"
            )

    fig.colorbar(
        im,
        ax=ax,
        label="Jaccard similarity",
        fraction=0.046,
        pad=0.04
    )

    plt.tight_layout()

    save_figure(
        fig,
        f"Fig2_jaccard_heatmap_{network}"
    )


# --------------------------------------------------
# FIGURE 3: SHARED DRUG ASSOCIATION HEATMAPS
# --------------------------------------------------

shared = pd.read_csv(
    tables / "network_shared_drugs_pairwise.csv"
)

for network in ["comprehensive", "conservative"]:

    subset = shared[
        shared["Network"] == network
    ]

    matrix = pd.DataFrame(
        np.zeros((4, 4)),
        index=genes,
        columns=genes
    )

    for _, row in subset.iterrows():
        g1 = row["Gene_1"]
        g2 = row["Gene_2"]
        value = row["Shared_Drug_Count"]

        matrix.loc[g1, g2] = value
        matrix.loc[g2, g1] = value

    fig, ax = plt.subplots(figsize=(7, 6))

    im = ax.imshow(
        matrix.values,
        vmin=0,
        vmax=85,
        cmap="Blues"
    )

    ax.set_xticks(range(4))
    ax.set_yticks(range(4))
    ax.set_xticklabels(genes)
    ax.set_yticklabels(genes)

    ax.set_title(
        f"Shared Drug Associations\n"
        f"{network.capitalize()} Network"
    )

    for i in range(4):
        for j in range(4):

            value = int(matrix.iloc[i, j])

            ax.text(
                j, i,
                str(value),
                ha="center",
                va="center",
                fontsize=10,
                color="white" if value > 45 else "black"
            )

    fig.colorbar(
        im,
        ax=ax,
        label="Number of shared drug labels",
        fraction=0.046,
        pad=0.04
    )

    plt.tight_layout()

    save_figure(
        fig,
        f"Fig3_shared_drugs_{network}"
    )


# --------------------------------------------------
# FIGURE 4: NORMALIZED BIPARTITE CONNECTIVITY
# GROUPED HORIZONTAL BAR CHART
# --------------------------------------------------

connectivity = pd.read_csv(
    tables / "bipartite_normalized_gene_connectivity.csv"
)

pivot = connectivity.pivot(
    index="Gene",
    columns="Network",
    values="Bipartite_Normalized_Connectivity"
).reindex(genes)

y = np.arange(len(genes))
height = 0.36

fig, ax = plt.subplots(figsize=(9, 6))

bars1 = ax.barh(
    y - height / 2,
    pivot["comprehensive"],
    height,
    label="Comprehensive"
)

bars2 = ax.barh(
    y + height / 2,
    pivot["conservative"],
    height,
    label="Conservative"
)

ax.bar_label(
    bars1,
    fmt="%.3f",
    padding=4,
    fontsize=9
)

ax.bar_label(
    bars2,
    fmt="%.3f",
    padding=4,
    fontsize=9
)

ax.set_yticks(y)
ax.set_yticklabels(genes)
ax.invert_yaxis()

ax.set_xlabel("Normalized bipartite connectivity")
ax.set_ylabel("Cancer-associated gene")
ax.set_title("Normalized Gene–Drug Network Connectivity")

ax.set_xlim(0, 0.62)
ax.legend(frameon=False)

ax.spines[["top", "right"]].set_visible(False)

plt.tight_layout()

save_figure(
    fig,
    "Fig4_normalized_bipartite_connectivity"
)


# --------------------------------------------------
# FINAL OUTPUT
# --------------------------------------------------

print("\nPUBLICATION FIGURES GENERATED")
print("=" * 65)

for f in sorted(figures.glob("Fig*.png")):
    print(f.name)

print("\nNew publication figures:")
for name in [
    "Fig1_gene_drug_association_counts",
    "Fig2_jaccard_heatmap_comprehensive",
    "Fig2_jaccard_heatmap_conservative",
    "Fig3_shared_drugs_comprehensive",
    "Fig3_shared_drugs_conservative",
    "Fig4_normalized_bipartite_connectivity"
]:
    print(name + ".png")
    print(name + ".pdf")

print("\nSTEP 34 COMPLETED")
