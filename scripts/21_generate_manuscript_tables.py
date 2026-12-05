import pandas as pd
import networkx as nx
from pathlib import Path

base = Path("results/tables")
base.mkdir(parents=True, exist_ok=True)

print("\nGENERATING MANUSCRIPT TABLES")
print("=" * 70)

# --------------------------------------------------
# TABLE 1: GENE-WISE INTEGRATED EVIDENCE
# --------------------------------------------------

integrated = pd.read_csv(
    base / "integrated_pairs_with_regimen_classification.csv"
)

rows = []

for gene in ["BRCA1", "EGFR", "ERBB2", "TP53"]:

    subset = integrated[
        integrated["Gene_Symbol"] == gene
    ]

    dgidb_count = int(
        subset["Has_DGIdb_Evidence"].fillna(False).sum()
    )

    clinpgx_count = int(
        subset["Has_ClinPGx_Evidence"].fillna(False).sum()
    )

    shared_count = int((
        subset["Has_DGIdb_Evidence"].fillna(False)
        & subset["Has_ClinPGx_Evidence"].fillna(False)
    ).sum())

    rows.append({
        "Gene": gene,
        "DGIdb_Associations": dgidb_count,
        "ClinPGx_Associations": clinpgx_count,
        "Shared_Associations": shared_count,
        "Integrated_Associations": len(subset)
    })

table1 = pd.DataFrame(rows)

table1.to_csv(
    base / "manuscript_table_01_gene_wise_evidence.csv",
    index=False
)

# --------------------------------------------------
# TABLE 2: EVIDENCE PROVENANCE
# --------------------------------------------------

categories = (
    integrated["ClinPGx_Evidence_Category"]
    .value_counts()
    .rename_axis("Evidence_Category")
    .reset_index(name="Gene_Drug_Pairs")
)

categories["Percentage"] = (
    categories["Gene_Drug_Pairs"]
    / len(integrated) * 100
).round(2)

categories.to_csv(
    base / "manuscript_table_02_evidence_provenance.csv",
    index=False
)

# --------------------------------------------------
# TABLE 3: NETWORK CHARACTERISTICS
# --------------------------------------------------

network_files = {
    "Comprehensive": base / "comprehensive_network.graphml",
    "Conservative": base / "conservative_network.graphml"
}

network_rows = []

for name, filepath in network_files.items():

    G = nx.read_graphml(filepath)

    genes = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "gene"
    ]

    drugs = [
        n for n, d in G.nodes(data=True)
        if d.get("node_type") == "drug"
    ]

    network_rows.append({
        "Network": name,
        "Gene_Nodes": len(genes),
        "Drug_Nodes": len(drugs),
        "Total_Nodes": G.number_of_nodes(),
        "Edges": G.number_of_edges(),
        "Connected_Components":
            nx.number_connected_components(G),
        "Bipartite": nx.is_bipartite(G),
        "Isolated_Nodes": len(list(nx.isolates(G)))
    })

table3 = pd.DataFrame(network_rows)

table3.to_csv(
    base / "manuscript_table_03_network_characteristics.csv",
    index=False
)

# --------------------------------------------------
# TABLE 4: PAIRWISE DRUG OVERLAP
# --------------------------------------------------

shared = pd.read_csv(
    base / "network_shared_drugs_pairwise.csv"
)

jaccard = pd.read_csv(
    base / "network_jaccard_similarity.csv"
)

# The shared-drug table already contains Jaccard similarity.
# Avoid merging a second copy of the same column.
table4 = shared[
    [
        "Network",
        "Gene_1",
        "Gene_2",
        "Shared_Drug_Count",
        "Jaccard_Similarity",
        "Shared_Drugs"
    ]
].copy()

table4.to_csv(
    base / "manuscript_table_04_pairwise_drug_overlap.csv",
    index=False
)

# --------------------------------------------------
# TABLE 5: CLINPGX EVIDENCE STATUS
# --------------------------------------------------

clinpgx = pd.read_csv(
    base / "clinpgx_individual_drug_evidence.csv"
)

status = clinpgx["Is_Associated"].map(
    lambda x:
        "Positive" if str(x).lower() == "true"
        else "Negative" if str(x).lower() == "false"
        else "Unknown"
)

table5 = (
    status.value_counts()
    .reindex(["Positive", "Negative", "Unknown"], fill_value=0)
    .rename_axis("Evidence_Status")
    .reset_index(name="Evidence_Records")
)

table5["Percentage"] = (
    table5["Evidence_Records"]
    / len(clinpgx) * 100
).round(2)

table5.to_csv(
    base / "manuscript_table_05_clinpgx_evidence_status.csv",
    index=False
)

# --------------------------------------------------
# DISPLAY TABLES
# --------------------------------------------------

tables = {
    "TABLE 1: GENE-WISE EVIDENCE": table1,
    "TABLE 2: EVIDENCE PROVENANCE": categories,
    "TABLE 3: NETWORK CHARACTERISTICS": table3,
    "TABLE 4: PAIRWISE DRUG OVERLAP": table4,
    "TABLE 5: CLINPGX EVIDENCE STATUS": table5
}

for title, df in tables.items():
    print("\n" + title)
    print("-" * 70)
    print(df.to_string(index=False))

print("\n" + "=" * 70)
print("MANUSCRIPT TABLES GENERATED")

for i in range(1, 6):
    print(
        f"manuscript_table_0{i}_"
        + [
            "gene_wise_evidence.csv",
            "evidence_provenance.csv",
            "network_characteristics.csv",
            "pairwise_drug_overlap.csv",
            "clinpgx_evidence_status.csv"
        ][i - 1]
    )

print("\nSTEP 24 COMPLETED")
