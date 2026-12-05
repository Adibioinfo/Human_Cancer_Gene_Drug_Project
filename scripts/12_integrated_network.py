import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
import re

from pathlib import Path

TABLES = Path("results/tables")
FIGURES = Path("results/figures")

FIGURES.mkdir(parents=True, exist_ok=True)


def normalize_drug(value):
    if pd.isna(value):
        return None

    value = str(value).strip().lower()
    value = re.sub(r"[^a-z0-9]", "", value)

    return value if value else None


# ------------------------------------------------
# 1. Load datasets
# ------------------------------------------------

dgidb = pd.read_csv(
    TABLES / "unique_gene_drug_pairs.csv"
)

matched = pd.read_csv(
    TABLES / "integrated_gene_drug_evidence.csv"
)

unmatched = pd.read_csv(
    TABLES / "clinpgx_evidence_not_matched_to_dgidb.csv"
)

# ------------------------------------------------
# 2. Prepare DGIdb pairs
# ------------------------------------------------

dgidb["Gene_Symbol"] = dgidb["Gene"].str.upper()

dgidb["Drug_Normalized"] = (
    dgidb["Drug"].apply(normalize_drug)
)

# ------------------------------------------------
# 3. Combine all ClinPGx evidence
# ------------------------------------------------

clinpgx_columns = [
    "Gene_Symbol",
    "Drug_Normalized",
    "Evidence_Type",
    "Association_Status",
    "Variant",
    "DOI"
]

matched_evidence = matched[clinpgx_columns].copy()

unmatched_evidence = unmatched[clinpgx_columns].copy()

clinpgx = pd.concat(
    [matched_evidence, unmatched_evidence],
    ignore_index=True
)

clinpgx = clinpgx.dropna(
    subset=["Gene_Symbol", "Drug_Normalized"]
)

# ------------------------------------------------
# 4. Aggregate ClinPGx evidence by gene-drug pair
# ------------------------------------------------

clinpgx_summary = (
    clinpgx.groupby(
        ["Gene_Symbol", "Drug_Normalized"]
    )
    .agg(
        ClinPGx_Records=("Evidence_Type", "size"),

        Variant_Records=(
            "Evidence_Type",
            lambda x: (x == "ClinPGx_Variant").sum()
        ),

        Clinical_Records=(
            "Evidence_Type",
            lambda x: (x == "ClinPGx_Clinical").sum()
        ),

        Positive_Associations=(
            "Association_Status",
            lambda x: (x == "Positive").sum()
        ),

        Negative_Associations=(
            "Association_Status",
            lambda x: (x == "Negative").sum()
        ),

        Unique_Variants=("Variant", "nunique"),

        Unique_DOIs=("DOI", "nunique")
    )
    .reset_index()
)

# ------------------------------------------------
# 5. Create integrated network
# ------------------------------------------------

G = nx.Graph()

# Add gene nodes
genes = ["EGFR", "TP53", "BRCA1", "ERBB2"]

for gene in genes:
    G.add_node(
        "GENE_" + gene,
        node_type="Gene",
        label=gene
    )

# Add DGIdb gene-drug edges
for _, row in dgidb.iterrows():

    gene = row["Gene_Symbol"]
    drug = row["Drug_Normalized"]

    if pd.isna(gene) or pd.isna(drug):
        continue

    gene_node = "GENE_" + gene
    drug_node = "DRUG_" + drug

    G.add_node(
        drug_node,
        node_type="Drug",
        label=str(row["Drug"])
    )

    G.add_edge(
        gene_node,
        drug_node,
        DGIdb_support=True,
        interaction_types=str(row["Interaction_Types"])
        if pd.notna(row["Interaction_Types"]) else "",
        evidence_sources=str(row["Evidence_Sources"])
        if pd.notna(row["Evidence_Sources"]) else ""
    )

# Add ClinPGx evidence to corresponding edges
for _, row in clinpgx_summary.iterrows():

    gene_node = "GENE_" + row["Gene_Symbol"]
    drug_node = "DRUG_" + row["Drug_Normalized"]

    if not G.has_node(gene_node):
        G.add_node(
            gene_node,
            node_type="Gene",
            label=row["Gene_Symbol"]
        )

    if not G.has_node(drug_node):
        G.add_node(
            drug_node,
            node_type="Drug",
            label=row["Drug_Normalized"]
        )

    if not G.has_edge(gene_node, drug_node):
        G.add_edge(
            gene_node,
            drug_node,
            DGIdb_support=False,
            interaction_types="",
            evidence_sources=""
        )

    G.edges[gene_node, drug_node].update({
        "ClinPGx_support": True,
        "ClinPGx_records": int(row["ClinPGx_Records"]),
        "Variant_records": int(row["Variant_Records"]),
        "Clinical_records": int(row["Clinical_Records"]),
        "Positive_associations": int(row["Positive_Associations"]),
        "Negative_associations": int(row["Negative_Associations"]),
        "Unique_variants": int(row["Unique_Variants"]),
        "Unique_DOIs": int(row["Unique_DOIs"])
    })

# ------------------------------------------------
# 6. Save complete network
# ------------------------------------------------

nx.write_graphml(
    G,
    TABLES / "integrated_gene_drug_pharmacogenomic_network.graphml"
)

# ------------------------------------------------
# 7. Export network edge table
# ------------------------------------------------

edge_rows = []

for source, target, data in G.edges(data=True):

    source_type = G.nodes[source]["node_type"]

    if source_type == "Gene":
        gene_node = source
        drug_node = target
    else:
        gene_node = target
        drug_node = source

    edge_rows.append({
        "Gene": G.nodes[gene_node]["label"],
        "Drug": G.nodes[drug_node]["label"],
        "DGIdb_support": data.get("DGIdb_support", False),
        "ClinPGx_support": data.get("ClinPGx_support", False),
        "Interaction_Types": data.get("interaction_types", ""),
        "Evidence_Sources": data.get("evidence_sources", ""),
        "ClinPGx_Records": data.get("ClinPGx_records", 0),
        "Variant_Records": data.get("Variant_records", 0),
        "Clinical_Records": data.get("Clinical_records", 0),
        "Positive_Associations": data.get("Positive_associations", 0),
        "Negative_Associations": data.get("Negative_associations", 0),
        "Unique_Variants": data.get("Unique_variants", 0),
        "Unique_DOIs": data.get("Unique_DOIs", 0)
    })

edge_df = pd.DataFrame(edge_rows)

edge_df.to_csv(
    TABLES / "integrated_network_edge_list.csv",
    index=False
)

# ------------------------------------------------
# 8. Create focused visualization
# ------------------------------------------------

# Show only edges supported by ClinPGx.
# This keeps the visualization readable.

H = nx.Graph()

for node, data in G.nodes(data=True):
    H.add_node(node, **data)

for u, v, data in G.edges(data=True):

    if data.get("ClinPGx_support", False):
        H.add_edge(u, v, **data)

plt.figure(figsize=(17, 12))

pos = nx.spring_layout(
    H,
    seed=42,
    k=0.8,
    iterations=100
)

gene_nodes = [
    n for n, d in H.nodes(data=True)
    if d["node_type"] == "Gene"
]

drug_nodes = [
    n for n, d in H.nodes(data=True)
    if d["node_type"] == "Drug"
]

nx.draw_networkx_nodes(
    H,
    pos,
    nodelist=gene_nodes,
    node_size=2200,
    node_color="lightblue",
    edgecolors="navy"
)

nx.draw_networkx_nodes(
    H,
    pos,
    nodelist=drug_nodes,
    node_size=650,
    node_color="lightgreen",
    edgecolors="darkgreen"
)

nx.draw_networkx_edges(
    H,
    pos,
    width=1.3,
    alpha=0.55
)

labels = {
    n: d["label"]
    for n, d in H.nodes(data=True)
}

nx.draw_networkx_labels(
    H,
    pos,
    labels=labels,
    font_size=8
)

plt.title(
    "Integrated Cancer Gene–Drug–Pharmacogenomic Network",
    fontsize=15
)

plt.axis("off")
plt.tight_layout()

plt.savefig(
    FIGURES / "integrated_pharmacogenomic_network.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# ------------------------------------------------
# 9. Print network statistics
# ------------------------------------------------

print("\nINTEGRATED NETWORK CONSTRUCTION COMPLETED")
print("=" * 65)

print("Total nodes:", G.number_of_nodes())
print("Total edges:", G.number_of_edges())

print(
    "Gene nodes:",
    sum(
        1 for _, d in G.nodes(data=True)
        if d["node_type"] == "Gene"
    )
)

print(
    "Drug nodes:",
    sum(
        1 for _, d in G.nodes(data=True)
        if d["node_type"] == "Drug"
    )
)

print(
    "DGIdb-supported edges:",
    sum(
        1 for _, _, d in G.edges(data=True)
        if d.get("DGIdb_support", False)
    )
)

print(
    "ClinPGx-supported edges:",
    sum(
        1 for _, _, d in G.edges(data=True)
        if d.get("ClinPGx_support", False)
    )
)

print("\nGENERATED FILES:")

print(
    TABLES /
    "integrated_gene_drug_pharmacogenomic_network.graphml"
)

print(
    TABLES /
    "integrated_network_edge_list.csv"
)

print(
    FIGURES /
    "integrated_pharmacogenomic_network.png"
)

print("\nSTEP 14 COMPLETED")
