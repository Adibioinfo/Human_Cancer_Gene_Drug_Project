import pandas as pd
import networkx as nx
from pathlib import Path

base = Path("results/tables")
base.mkdir(parents=True, exist_ok=True)

files = {
    "comprehensive": base / "integrated_pairs_with_regimen_classification.csv",
    "conservative": base / "conservative_integrated_gene_drug_pairs.csv"
}

def make_graph(df, label):
    G = nx.Graph(network_type="bipartite_gene_drug",
                 analysis_set=label)

    for _, row in df.iterrows():
        gene = str(row["Gene_Symbol"])
        drug = str(row["Drug_Normalized"])

        gene_node = f"GENE:{gene}"
        drug_node = f"DRUG:{drug}"

        G.add_node(
            gene_node,
            node_type="gene",
            gene_symbol=gene,
            bipartite=0
        )

        G.add_node(
            drug_node,
            node_type="drug",
            drug_name=drug,
            bipartite=1
        )

        def as_bool(value):
            if pd.isna(value):
                return False
            if isinstance(value, bool):
                return value
            return str(value).strip().lower() in ["true", "1", "yes"]

        G.add_edge(
            gene_node,
            drug_node,
            Has_DGIdb_Evidence=as_bool(row["Has_DGIdb_Evidence"]),
            Has_ClinPGx_Evidence=as_bool(row["Has_ClinPGx_Evidence"]),
            Has_Single_Drug_ClinPGx_Evidence=as_bool(
                row["Has_Single_Drug_ClinPGx_Evidence"]
            ),
            Has_Regimen_Derived_ClinPGx_Evidence=as_bool(
                row["Has_Regimen_Derived_ClinPGx_Evidence"]
            ),
            ClinPGx_Evidence_Category=str(
                row["ClinPGx_Evidence_Category"]
            ),
            Evidence_Sources=str(row.get("Evidence_Sources", "")),
            Interaction_Types=str(row.get("Interaction_Types", ""))
        )

    return G


def save_network(G, label):
    graph_file = base / f"{label}_network.graphml"
    edge_file = base / f"{label}_network_edge_list.csv"
    summary_file = base / f"{label}_network_gene_summary.csv"

    nx.write_graphml(G, graph_file)

    edges = []
    for gene_node, drug_node, data in G.edges(data=True):
        edges.append({
            "Gene": G.nodes[gene_node].get("gene_symbol"),
            "Drug": G.nodes[drug_node].get("drug_name"),
            **data
        })

    pd.DataFrame(edges).to_csv(edge_file, index=False)

    summary = []
    for node, data in G.nodes(data=True):
        if data.get("node_type") == "gene":
            neighbors = list(G.neighbors(node))
            summary.append({
                "Gene": data["gene_symbol"],
                "Drug_Degree": len(neighbors),
                "DGIdb_Supported_Edges": sum(
                    G.edges[node, n]["Has_DGIdb_Evidence"]
                    for n in neighbors
                ),
                "ClinPGx_Supported_Edges": sum(
                    G.edges[node, n]["Has_ClinPGx_Evidence"]
                    for n in neighbors
                ),
                "Single_Drug_ClinPGx_Edges": sum(
                    G.edges[node, n]["Has_Single_Drug_ClinPGx_Evidence"]
                    for n in neighbors
                ),
                "Regimen_Derived_ClinPGx_Edges": sum(
                    G.edges[node, n]["Has_Regimen_Derived_ClinPGx_Evidence"]
                    for n in neighbors
                )
            })

    pd.DataFrame(summary).to_csv(summary_file, index=False)

    return graph_file, edge_file, summary_file


graphs = {}

for label, filename in files.items():
    df = pd.read_csv(filename)
    G = make_graph(df, label)
    graphs[label] = G

    graph_file, edge_file, summary_file = save_network(G, label)

    print(f"\n{label.upper()} NETWORK")
    print("-" * 60)
    print("Input gene-drug pairs:", len(df))
    print("Nodes:", G.number_of_nodes())
    print("Gene nodes:", sum(
        d["node_type"] == "gene" for _, d in G.nodes(data=True)
    ))
    print("Drug nodes:", sum(
        d["node_type"] == "drug" for _, d in G.nodes(data=True)
    ))
    print("Edges:", G.number_of_edges())
    print("Connected components:", nx.number_connected_components(G))
    print("Bipartite:", nx.is_bipartite(G))
    print("Self-loops:", nx.number_of_selfloops(G))

    print("\nSaved:")
    print(graph_file)
    print(edge_file)
    print(summary_file)

print("\nNETWORK COMPARISON")
print("=" * 60)

for label, G in graphs.items():
    print(
        f"{label.capitalize()}: "
        f"{G.number_of_nodes()} nodes, "
        f"{G.number_of_edges()} edges"
    )

print("\nSTEP 18 COMPLETED")
