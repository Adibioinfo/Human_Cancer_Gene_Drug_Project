import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt

from pathlib import Path
from collections import Counter

# Project directories
BASE = Path(__file__).resolve().parent.parent

INPUT = BASE / "results/tables/unique_gene_drug_pairs.csv"
TABLES = BASE / "results/tables"
FIGURES = BASE / "results/figures"

TABLES.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)

print("\nHUMAN CANCER GENE-DRUG NETWORK ANALYSIS")
print("=" * 60)

# Load cleaned interaction dataset
df = pd.read_csv(INPUT)

# Initialize bipartite graph
G = nx.Graph()

genes = ["EGFR", "TP53", "BRCA1", "ERBB2"]

# Add gene nodes
for gene in genes:
    G.add_node(
        gene,
        node_type="Gene"
    )

# Add drug nodes and edges
for _, row in df.iterrows():

    gene = row["Gene"]
    drug = row["Drug"]

    if not gene or not drug:
        continue

    G.add_node(
        drug,
        node_type="Drug"
    )

    G.add_edge(
        gene,
        drug,
        interaction_type=str(row["Interaction_Types"]),
        evidence_sources=str(row["Evidence_Sources"])
    )

# Save complete network
nx.write_graphml(
    G,
    TABLES / "complete_gene_drug_network.graphml"
)

# Calculate gene degrees
gene_degrees = []

for gene in genes:

    if gene in G:

        gene_degrees.append({
            "Gene": gene,
            "Associated_Drugs": G.degree(gene)
        })

degree_df = pd.DataFrame(gene_degrees)

degree_df.to_csv(
    TABLES / "gene_network_degree.csv",
    index=False
)

# Identify drugs associated with multiple genes
drug_gene_map = {}

for drug in df["Drug"].dropna().unique():

    associated_genes = sorted(
        df.loc[df["Drug"] == drug, "Gene"].unique()
    )

    drug_gene_map[drug] = associated_genes

shared_records = []

for drug, associated_genes in drug_gene_map.items():

    if len(associated_genes) > 1:

        shared_records.append({
            "Drug": drug,
            "Number_of_Genes": len(associated_genes),
            "Associated_Genes": "; ".join(associated_genes)
        })

shared_df = pd.DataFrame(shared_records)

if not shared_df.empty:

    shared_df = shared_df.sort_values(
        "Number_of_Genes",
        ascending=False
    )

shared_df.to_csv(
    TABLES / "shared_drugs_across_genes.csv",
    index=False
)

# Calculate drug degree
drug_degrees = {
    node: G.degree(node)
    for node, data in G.nodes(data=True)
    if data.get("node_type") == "Drug"
}

# Select top 25 drugs for readable visualization
top_drugs = [
    drug for drug, degree in
    sorted(
        drug_degrees.items(),
        key=lambda x: x[1],
        reverse=True
    )[:25]
]

# Create focused visualization
selected_nodes = genes + top_drugs

H = G.subgraph(selected_nodes).copy()

# Separate node positions
pos = nx.spring_layout(
    H,
    seed=42,
    k=0.8,
    iterations=150
)

gene_nodes = [
    n for n, d in H.nodes(data=True)
    if d.get("node_type") == "Gene"
]

drug_nodes = [
    n for n, d in H.nodes(data=True)
    if d.get("node_type") == "Drug"
]

plt.figure(figsize=(18, 13))

nx.draw_networkx_nodes(
    H,
    pos,
    nodelist=gene_nodes,
    node_size=2200,
    node_color="tomato",
    edgecolors="black"
)

nx.draw_networkx_nodes(
    H,
    pos,
    nodelist=drug_nodes,
    node_size=650,
    node_color="skyblue",
    edgecolors="black"
)

nx.draw_networkx_edges(
    H,
    pos,
    width=1.2,
    alpha=0.5
)

nx.draw_networkx_labels(
    H,
    pos,
    font_size=9,
    font_weight="bold"
)

plt.title(
    "Human Cancer Gene-Drug Interaction Network\n"
    "EGFR, TP53, BRCA1 and ERBB2",
    fontsize=16
)

plt.axis("off")
plt.tight_layout()

plt.savefig(
    FIGURES / "human_gene_drug_network.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# Print results
print("\nNETWORK STATISTICS")

print("Total network nodes:", G.number_of_nodes())
print("Total network edges:", G.number_of_edges())

print("\nGENE NETWORK DEGREE")

print(degree_df.to_string(index=False))

print("\nDRUGS ASSOCIATED WITH MULTIPLE GENES")

if not shared_df.empty:
    print(shared_df.head(20).to_string(index=False))
else:
    print("No shared drugs identified.")

print("\nGENERATED FILES")

print("complete_gene_drug_network.graphml")
print("gene_network_degree.csv")
print("shared_drugs_across_genes.csv")
print("human_gene_drug_network.png")

print("\nNETWORK ANALYSIS COMPLETED")
