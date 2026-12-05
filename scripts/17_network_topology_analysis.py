import networkx as nx
import pandas as pd
from itertools import combinations
from pathlib import Path

base = Path("results/tables")

files = {
    "comprehensive": base / "comprehensive_network.graphml",
    "conservative": base / "conservative_network.graphml"
}

all_gene_summaries = []
all_shared_drugs = []
all_similarities = []
all_multi_target_drugs = []

for label, filepath in files.items():

    G = nx.read_graphml(filepath)

    gene_nodes = {
        d["gene_symbol"]: n
        for n, d in G.nodes(data=True)
        if d.get("node_type") == "gene"
    }

    drug_nodes = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "drug"
    ]

    drug_sets = {}

    print(f"\n{label.upper()} NETWORK")
    print("=" * 65)

    for gene, node in gene_nodes.items():

        drugs = {
            G.nodes[neighbor]["drug_name"]
            for neighbor in G.neighbors(node)
        }

        drug_sets[gene] = drugs

        degree = G.degree(node)
        centrality = nx.degree_centrality(G)[node]

        all_gene_summaries.append({
            "Network": label,
            "Gene": gene,
            "Drug_Associations": degree,
            "Degree_Centrality": centrality
        })

        print(
            f"{gene}: {degree} drug associations; "
            f"degree centrality = {centrality:.6f}"
        )

    # Identify drugs associated with multiple genes
    multi_target_count = 0

    for drug_node in drug_nodes:

        associated_genes = [
            G.nodes[n]["gene_symbol"]
            for n in G.neighbors(drug_node)
        ]

        if len(associated_genes) > 1:

            multi_target_count += 1

            all_multi_target_drugs.append({
                "Network": label,
                "Drug": G.nodes[drug_node]["drug_name"],
                "Number_of_Genes": len(associated_genes),
                "Associated_Genes": "; ".join(
                    sorted(associated_genes)
                )
            })

    print("\nDrugs associated with multiple genes:",
          multi_target_count)

    # Pairwise shared-drug analysis
    for gene1, gene2 in combinations(sorted(drug_sets), 2):

        shared = drug_sets[gene1] & drug_sets[gene2]
        union = drug_sets[gene1] | drug_sets[gene2]

        jaccard = len(shared) / len(union) if union else 0

        all_shared_drugs.append({
            "Network": label,
            "Gene_1": gene1,
            "Gene_2": gene2,
            "Shared_Drug_Count": len(shared),
            "Jaccard_Similarity": jaccard,
            "Shared_Drugs": "; ".join(sorted(shared))
        })

        all_similarities.append({
            "Network": label,
            "Gene_1": gene1,
            "Gene_2": gene2,
            "Jaccard_Similarity": jaccard
        })

        print(
            f"\n{gene1} vs {gene2}: "
            f"{len(shared)} shared drugs; "
            f"Jaccard = {jaccard:.4f}"
        )

# Save results
pd.DataFrame(all_gene_summaries).to_csv(
    base / "network_gene_centrality.csv",
    index=False
)

pd.DataFrame(all_shared_drugs).to_csv(
    base / "network_shared_drugs_pairwise.csv",
    index=False
)

pd.DataFrame(all_similarities).to_csv(
    base / "network_jaccard_similarity.csv",
    index=False
)

pd.DataFrame(all_multi_target_drugs).to_csv(
    base / "network_multi_gene_drugs.csv",
    index=False
)

print("\nOUTPUT FILES")
print("=" * 65)
print("network_gene_centrality.csv")
print("network_shared_drugs_pairwise.csv")
print("network_jaccard_similarity.csv")
print("network_multi_gene_drugs.csv")

print("\nSTEP 20 COMPLETED")
