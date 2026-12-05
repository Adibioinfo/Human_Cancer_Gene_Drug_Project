import pandas as pd
import networkx as nx
from pathlib import Path

TABLES = Path("results/tables")

network_file = (
    TABLES /
    "integrated_gene_drug_pharmacogenomic_network.graphml"
)

edge_file = TABLES / "integrated_network_edge_list.csv"

G = nx.read_graphml(network_file)
edges = pd.read_csv(edge_file)

print("\nINTEGRATED NETWORK QUALITY CONTROL")
print("=" * 65)

# 1. Basic network statistics
print("\n1. NETWORK SIZE")

print("Nodes:", G.number_of_nodes())
print("Edges:", G.number_of_edges())

# 2. Node types
node_types = pd.Series([
    data.get("node_type")
    for _, data in G.nodes(data=True)
])

print("\n2. NODE TYPE DISTRIBUTION")
print(node_types.value_counts())

# 3. Edge support classification
print("\n3. EDGE SUPPORT CLASSIFICATION")

edges["DGIdb_support"] = (
    edges["DGIdb_support"].astype(str).str.lower() == "true"
)

edges["ClinPGx_support"] = (
    edges["ClinPGx_support"].astype(str).str.lower() == "true"
)

both = (
    edges["DGIdb_support"] &
    edges["ClinPGx_support"]
)

dgidb_only = (
    edges["DGIdb_support"] &
    ~edges["ClinPGx_support"]
)

clinpgx_only = (
    ~edges["DGIdb_support"] &
    edges["ClinPGx_support"]
)

print("Both resources:", both.sum())
print("DGIdb only:", dgidb_only.sum())
print("ClinPGx only:", clinpgx_only.sum())

# 4. Gene degree
print("\n4. GENE DEGREE")

for node, data in G.nodes(data=True):

    if data.get("node_type") == "Gene":

        print(
            data.get("label"),
            "Degree:",
            G.degree(node)
        )

# 5. Isolated nodes
print("\n5. ISOLATED NODES")

isolated = list(nx.isolates(G))

print("Number of isolated nodes:", len(isolated))

# 6. Connected components
components = list(nx.connected_components(G))

print("\n6. CONNECTED COMPONENTS")
print("Number:", len(components))

print(
    "Largest component:",
    max(len(c) for c in components)
)

# 7. Save report
report = pd.DataFrame({
    "Metric": [
        "Total nodes",
        "Total edges",
        "Both resources",
        "DGIdb only",
        "ClinPGx only",
        "Isolated nodes",
        "Connected components"
    ],
    "Value": [
        G.number_of_nodes(),
        G.number_of_edges(),
        int(both.sum()),
        int(dgidb_only.sum()),
        int(clinpgx_only.sum()),
        len(isolated),
        len(components)
    ]
})

report.to_csv(
    TABLES / "network_quality_control_report.csv",
    index=False
)

print("\nREPORT SAVED:")
print(TABLES / "network_quality_control_report.csv")

print("\nNETWORK QUALITY CONTROL COMPLETED")
