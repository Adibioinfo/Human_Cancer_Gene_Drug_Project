import networkx as nx
import pandas as pd
from pathlib import Path

base = Path("results/tables")

files = {
    "comprehensive": base / "comprehensive_network.graphml",
    "conservative": base / "conservative_network.graphml"
}

graphs = {
    name: nx.read_graphml(path)
    for name, path in files.items()
}

def inspect_network(name, G):
    print(f"\n{name.upper()} NETWORK QC")
    print("=" * 65)

    gene_nodes = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "gene"
    ]

    drug_nodes = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "drug"
    ]

    isolates = list(nx.isolates(G))

    invalid_edges = []
    for u, v in G.edges():
        types = {
            G.nodes[u].get("node_type"),
            G.nodes[v].get("node_type")
        }
        if types != {"gene", "drug"}:
            invalid_edges.append((u, v))

    duplicate_edges = len(list(G.edges())) - len(set(
        tuple(sorted(edge)) for edge in G.edges()
    ))

    print("Total nodes:", G.number_of_nodes())
    print("Gene nodes:", len(gene_nodes))
    print("Drug nodes:", len(drug_nodes))
    print("Edges:", G.number_of_edges())
    print("Connected components:", nx.number_connected_components(G))
    print("Is bipartite:", nx.is_bipartite(G))
    print("Is simple graph:", nx.number_of_selfloops(G) == 0)
    print("Isolated nodes:", len(isolates))
    print("Invalid gene-drug edges:", len(invalid_edges))
    print("Duplicate edges:", duplicate_edges)

    print("\nEdge evidence support:")
    for attribute in [
        "Has_DGIdb_Evidence",
        "Has_ClinPGx_Evidence",
        "Has_Single_Drug_ClinPGx_Evidence",
        "Has_Regimen_Derived_ClinPGx_Evidence"
    ]:
        count = sum(
            str(data.get(attribute, "False")).lower() == "true"
            for _, _, data in G.edges(data=True)
        )
        print(f"{attribute}: {count}")

    print("\nGene-level degree:")
    for node in sorted(gene_nodes):
        print(
            G.nodes[node].get("gene_symbol"),
            "->",
            G.degree(node)
        )

    return {
        "Network": name,
        "Nodes": G.number_of_nodes(),
        "Gene_Nodes": len(gene_nodes),
        "Drug_Nodes": len(drug_nodes),
        "Edges": G.number_of_edges(),
        "Components": nx.number_connected_components(G),
        "Is_Bipartite": nx.is_bipartite(G),
        "Isolated_Nodes": len(isolates),
        "Invalid_Edges": len(invalid_edges),
        "Duplicate_Edges": duplicate_edges
    }


summaries = []

for name, G in graphs.items():
    summaries.append(inspect_network(name, G))

pd.DataFrame(summaries).to_csv(
    base / "network_quality_control_summary.csv",
    index=False
)

# Compare edge sets
comprehensive = graphs["comprehensive"]
conservative = graphs["conservative"]

comprehensive_edges = set(comprehensive.edges())
conservative_edges = set(conservative.edges())

# Normalize edge order
def normalize_edges(edges):
    return {tuple(sorted(edge)) for edge in edges}

comp_set = normalize_edges(comprehensive_edges)
cons_set = normalize_edges(conservative_edges)

excluded_edges = comp_set - cons_set
common_edges = comp_set & cons_set

excluded_records = []

for u, v in excluded_edges:
    data = comprehensive.edges[u, v]

    gene_node = u if u.startswith("GENE:") else v
    drug_node = v if gene_node == u else u

    excluded_records.append({
        "Gene": comprehensive.nodes[gene_node].get("gene_symbol"),
        "Drug": comprehensive.nodes[drug_node].get("drug_name"),
        "DGIdb": data.get("Has_DGIdb_Evidence"),
        "ClinPGx": data.get("Has_ClinPGx_Evidence"),
        "Single_Drug_ClinPGx": data.get(
            "Has_Single_Drug_ClinPGx_Evidence"
        ),
        "Regimen_Derived_ClinPGx": data.get(
            "Has_Regimen_Derived_ClinPGx_Evidence"
        ),
        "Evidence_Category": data.get(
            "ClinPGx_Evidence_Category"
        )
    })

excluded_df = pd.DataFrame(excluded_records)
excluded_df = excluded_df.sort_values(["Gene", "Drug"]).reset_index(drop=True)

excluded_df.to_csv(
    base / "comprehensive_only_excluded_edges.csv",
    index=False
)

print("\nNETWORK SENSITIVITY COMPARISON")
print("=" * 65)
print("Comprehensive edges:", len(comp_set))
print("Conservative edges:", len(cons_set))
print("Common edges:", len(common_edges))
print("Comprehensive-only edges:", len(excluded_edges))

print("\nComprehensive-only associations:")
if len(excluded_df):
    print(excluded_df.to_string(index=False))
else:
    print("None")

print("\nQC OUTPUT FILES:")
print("network_quality_control_summary.csv")
print("comprehensive_only_excluded_edges.csv")

print("\nSTEP 19 COMPLETED")
