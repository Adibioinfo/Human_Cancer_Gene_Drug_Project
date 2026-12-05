import pandas as pd
import networkx as nx
from pathlib import Path

# --------------------------------------------------
# 1. Load corrected integrated dataset
# --------------------------------------------------

input_file = "results/tables/corrected_integrated_gene_drug_pairs.csv"

df = pd.read_csv(input_file)

required = [
    "Gene_Symbol",
    "Drug_Normalized",
    "Has_DGIdb_Evidence",
    "Has_ClinPGx_Evidence",
    "Evidence_Overlap"
]

missing = [c for c in required if c not in df.columns]

if missing:
    raise ValueError(f"Missing columns: {missing}")

df = df.dropna(subset=["Gene_Symbol", "Drug_Normalized"]).copy()

# --------------------------------------------------
# 2. Validate unique gene-drug pairs
# --------------------------------------------------

if df.duplicated(["Gene_Symbol", "Drug_Normalized"]).any():
    raise ValueError("Duplicate gene-drug pairs detected.")

# --------------------------------------------------
# 3. Construct bipartite network
# --------------------------------------------------

G = nx.Graph()

for gene in sorted(df["Gene_Symbol"].unique()):
    G.add_node(
        f"GENE:{gene}",
        label=gene,
        node_type="Gene",
        bipartite=0
    )

for _, row in df.iterrows():

    gene = str(row["Gene_Symbol"])
    drug = str(row["Drug_Normalized"])

    gene_node = f"GENE:{gene}"
    drug_node = f"DRUG:{drug}"

    if drug_node not in G:
        display_name = row.get("DGIdb_Drug", drug)

        if pd.isna(display_name):
            display_name = drug

        G.add_node(
            drug_node,
            label=str(display_name),
            normalized_name=drug,
            node_type="Drug",
            bipartite=1
        )

    def safe_int(value):
        return 0 if pd.isna(value) else int(value)

    G.add_edge(
        gene_node,
        drug_node,
        DGIdb_support=bool(row["Has_DGIdb_Evidence"]),
        ClinPGx_support=bool(row["Has_ClinPGx_Evidence"]),
        evidence_overlap=bool(row["Evidence_Overlap"]),
        ClinPGx_evidence_rows=safe_int(
            row.get("ClinPGx_Evidence_Rows", 0)
        ),
        positive_records=safe_int(
            row.get("Positive_Records", 0)
        ),
        negative_records=safe_int(
            row.get("Negative_Records", 0)
        ),
        unknown_records=safe_int(
            row.get("Unknown_Records", 0)
        )
    )

# --------------------------------------------------
# 4. Network statistics
# --------------------------------------------------

gene_nodes = [
    n for n, d in G.nodes(data=True)
    if d["node_type"] == "Gene"
]

drug_nodes = [
    n for n, d in G.nodes(data=True)
    if d["node_type"] == "Drug"
]

components = list(nx.connected_components(G))

gene_summary = []

for node in sorted(gene_nodes):

    gene = G.nodes[node]["label"]

    edges = list(G.edges(node, data=True))

    gene_summary.append({
        "Gene": gene,
        "Total_Drug_Associations": len(edges),
        "DGIdb_Associations": sum(
            e["DGIdb_support"] for _, _, e in edges
        ),
        "ClinPGx_Associations": sum(
            e["ClinPGx_support"] for _, _, e in edges
        ),
        "Shared_Database_Associations": sum(
            e["evidence_overlap"] for _, _, e in edges
        )
    })

gene_summary = pd.DataFrame(gene_summary)

# --------------------------------------------------
# 5. Export edge list
# --------------------------------------------------

edge_records = []

for gene_node, drug_node, data in G.edges(data=True):

    gene = G.nodes[gene_node]["label"]
    drug = G.nodes[drug_node]["normalized_name"]

    edge_records.append({
        "Gene": gene,
        "Drug_Normalized": drug,
        **data
    })

edge_df = pd.DataFrame(edge_records)

# --------------------------------------------------
# 6. Save outputs
# --------------------------------------------------

Path("results/tables").mkdir(parents=True, exist_ok=True)

nx.write_graphml(
    G,
    "results/tables/corrected_integrated_network.graphml"
)

edge_df.to_csv(
    "results/tables/corrected_integrated_network_edge_list.csv",
    index=False
)

gene_summary.to_csv(
    "results/tables/corrected_network_gene_summary.csv",
    index=False
)

# --------------------------------------------------
# 7. Network quality report
# --------------------------------------------------

print("\nCORRECTED INTEGRATED NETWORK REPORT")
print("=" * 70)

print("Total nodes:", G.number_of_nodes())
print("Gene nodes:", len(gene_nodes))
print("Drug nodes:", len(drug_nodes))
print("Total edges:", G.number_of_edges())

print("\nDatabase-supported edges:")

print("DGIdb:",
      sum(d["DGIdb_support"] for _, _, d in G.edges(data=True)))

print("ClinPGx:",
      sum(d["ClinPGx_support"] for _, _, d in G.edges(data=True)))

print("Both databases:",
      sum(d["evidence_overlap"] for _, _, d in G.edges(data=True)))

print("\nConnected components:", len(components))
print("Largest component:",
      max(len(c) for c in components))

print("\nGene-wise network summary:")
print(gene_summary.to_string(index=False))

print("\nNetwork validation:")
print("Is bipartite:", nx.is_bipartite(G))
print("Contains self-loops:", nx.number_of_selfloops(G))
print("Is simple graph:", nx.number_of_edges(G) == len(edge_df))

print("\nSaved files:")
print("results/tables/corrected_integrated_network.graphml")
print("results/tables/corrected_integrated_network_edge_list.csv")
print("results/tables/corrected_network_gene_summary.csv")

print("\nNETWORK CONSTRUCTION COMPLETED")
