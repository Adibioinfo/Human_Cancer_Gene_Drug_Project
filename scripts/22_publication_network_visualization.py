from pathlib import Path
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

# --------------------------------------------------
# PATHS
# --------------------------------------------------

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"

FIGURES.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# LOAD NETWORKS
# --------------------------------------------------

G_comp = nx.read_graphml(TABLES / "comprehensive_network.graphml")
G_cons = nx.read_graphml(TABLES / "conservative_network.graphml")

# --------------------------------------------------
# VALIDATE NETWORK STRUCTURE
# --------------------------------------------------

expected = {
    "comprehensive": (896, 1050),
    "conservative": (890, 1040)
}

for name, G in [
    ("comprehensive", G_comp),
    ("conservative", G_cons)
]:
    assert (G.number_of_nodes(), G.number_of_edges()) == expected[name]

    genes = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "gene"
    ]

    drugs = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "drug"
    ]

    assert len(genes) == 4
    assert nx.is_bipartite(G)

    print(
        f"{name}: {len(genes)} genes, "
        f"{len(drugs)} drugs, {G.number_of_edges()} edges"
    )

# --------------------------------------------------
# CONSISTENT GENE POSITIONS
# --------------------------------------------------

gene_order = ["BRCA1", "EGFR", "ERBB2", "TP53"]

gene_positions = {
    "BRCA1": (-1.5, 1.0),
    "EGFR": (1.5, 1.0),
    "ERBB2": (-1.5, -1.0),
    "TP53": (1.5, -1.0)
}

# --------------------------------------------------
# EVIDENCE CLASSIFICATION
# --------------------------------------------------

def classify_edge(data):
    dgidb = data.get("Has_DGIdb_Evidence")
    clinpgx = data.get("Has_ClinPGx_Evidence")

    if dgidb and clinpgx:
        return "Both databases"

    if dgidb:
        return "DGIdb only"

    if clinpgx:
        return "ClinPGx only"

    return "Unclassified"


edge_styles = {
    "DGIdb only": {
        "color": "#8AA6B8",
        "alpha": 0.12
    },
    "Both databases": {
        "color": "#168C82",
        "alpha": 0.75
    },
    "ClinPGx only": {
        "color": "#D97736",
        "alpha": 0.95
    }
}

# --------------------------------------------------
# FIGURE
# --------------------------------------------------

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})

fig, axes = plt.subplots(
    1, 2,
    figsize=(18, 10)
)

networks = [
    ("A", "Comprehensive network", G_comp),
    ("B", "Conservative network", G_cons)
]

for ax, (panel, title, G) in zip(axes, networks):

    # Identify nodes
    genes = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "gene"
    ]

    drugs = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "drug"
    ]

    # Drug positions: deterministic circular distribution
    drug_positions = {}

    sorted_drugs = sorted(drugs)

    angles = np.linspace(
        0,
        2 * np.pi,
        len(sorted_drugs),
        endpoint=False
    )

    for index, (drug, angle) in enumerate(zip(sorted_drugs, angles)):

        radius = 3.8 + (index % 100) / 99 * 1.4

        drug_positions[drug] = (
            radius * np.cos(angle),
            radius * np.sin(angle)
        )

    positions = {}

    for gene in genes:
        symbol = G.nodes[gene]["gene_symbol"]
        positions[gene] = gene_positions[symbol]

    positions.update(drug_positions)

    # Draw edges by evidence category
    for category in [
        "DGIdb only",
        "Both databases",
        "ClinPGx only"
    ]:

        selected_edges = [
            (u, v)
            for u, v, data in G.edges(data=True)
            if classify_edge(data) == category
        ]

        if selected_edges:
            style = edge_styles[category]

            nx.draw_networkx_edges(
                G,
                positions,
                edgelist=selected_edges,
                ax=ax,
                edge_color=style["color"],
                alpha=style["alpha"],
                width=0.45 if category == "DGIdb only" else 0.9
            )

    # Draw drug nodes
    nx.draw_networkx_nodes(
        G,
        positions,
        nodelist=drugs,
        node_size=7,
        node_color="#A9B9C4",
        edgecolors="none",
        ax=ax
    )

    # Draw gene nodes
    nx.draw_networkx_nodes(
        G,
        positions,
        nodelist=genes,
        node_size=1100,
        node_color="#174A68",
        edgecolors="white",
        linewidths=2,
        ax=ax
    )

    # Gene labels
    labels = {
        gene: G.nodes[gene]["gene_symbol"]
        for gene in genes
    }

    nx.draw_networkx_labels(
        G,
        positions,
        labels=labels,
        font_size=11,
        font_color="white",
        font_weight="bold",
        ax=ax
    )

    # Panel title and statistics
    ax.set_title(
        f"{panel}. {title}\n"
        f"{G.number_of_nodes()} nodes | "
        f"{G.number_of_edges()} associations",
        fontsize=13,
        fontweight="bold",
        pad=15
    )

    ax.set_aspect("equal")
    ax.axis("off")

# --------------------------------------------------
# LEGEND
# --------------------------------------------------

legend_elements = [
    Line2D(
        [0], [0],
        color=edge_styles["DGIdb only"]["color"],
        lw=2,
        label="DGIdb only"
    ),
    Line2D(
        [0], [0],
        color=edge_styles["Both databases"]["color"],
        lw=2,
        label="DGIdb + ClinPGx"
    ),
    Line2D(
        [0], [0],
        color=edge_styles["ClinPGx only"]["color"],
        lw=2,
        label="ClinPGx only"
    ),
    Line2D(
        [0], [0],
        marker="o",
        color="w",
        markerfacecolor="#174A68",
        markersize=10,
        label="Cancer-associated genes"
    ),
    Line2D(
        [0], [0],
        marker="o",
        color="w",
        markerfacecolor="#A9B9C4",
        markersize=6,
        label="Drug nodes"
    )
]

fig.legend(
    handles=legend_elements,
    loc="lower center",
    ncol=5,
    frameon=False,
    fontsize=10,
    bbox_to_anchor=(0.5, 0.04)
)

fig.suptitle(
    "Integrated Gene–Drug Association Networks",
    fontsize=17,
    fontweight="bold",
    y=0.97
)

fig.text(
    0.5,
    0.015,
    "ClinPGx-only edges represent regimen-derived evidence only.",
    ha="center",
    fontsize=9
)

plt.tight_layout(rect=[0, 0.09, 1, 0.93])

# --------------------------------------------------
# SAVE OUTPUTS
# --------------------------------------------------

fig.savefig(
    FIGURES / "Fig1_integrated_gene_drug_network.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    FIGURES / "Fig1_integrated_gene_drug_network.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print("\nNETWORK FIGURE GENERATED SUCCESSFULLY")
print("PNG: Fig1_integrated_gene_drug_network.png")
print("PDF: Fig1_integrated_gene_drug_network.pdf")
