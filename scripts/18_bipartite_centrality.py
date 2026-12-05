import networkx as nx
import pandas as pd
from pathlib import Path

base = Path("results/tables")

networks = {
    "comprehensive": base / "comprehensive_network.graphml",
    "conservative": base / "conservative_network.graphml"
}

results = []

for name, filepath in networks.items():

    G = nx.read_graphml(filepath)

    drug_nodes = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "drug"
    ]

    total_drugs = len(drug_nodes)

    print(f"\n{name.upper()} NETWORK")
    print("=" * 60)
    print("Total drug nodes:", total_drugs)

    for node, data in G.nodes(data=True):

        if data.get("node_type") != "gene":
            continue

        gene = data["gene_symbol"]
        degree = G.degree(node)

        normalized_connectivity = (
            degree / total_drugs if total_drugs else 0
        )

        results.append({
            "Network": name,
            "Gene": gene,
            "Drug_Associations": degree,
            "Total_Drug_Nodes": total_drugs,
            "Bipartite_Normalized_Connectivity":
                normalized_connectivity
        })

        print(
            f"{gene}: {degree}/{total_drugs} "
            f"= {normalized_connectivity:.4f}"
        )

df = pd.DataFrame(results)

df.to_csv(
    base / "bipartite_normalized_gene_connectivity.csv",
    index=False
)

print("\nSaved:")
print("results/tables/bipartite_normalized_gene_connectivity.csv")

print("\nSTEP 21 COMPLETED")
