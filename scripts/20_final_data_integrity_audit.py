import pandas as pd
import networkx as nx
from pathlib import Path

base = Path("results/tables")

def check(condition, description):
    status = "PASS" if condition else "FAIL"
    print(f"[{status}] {description}")
    return condition

print("\nFINAL RESEARCH DATA INTEGRITY AUDIT")
print("=" * 75)

checks = []

# --------------------------------------------------
# 1. Load master datasets
# --------------------------------------------------

integrated = pd.read_csv(
    base / "integrated_pairs_with_regimen_classification.csv"
)

dgidb = pd.read_csv(
    base / "corrected_dgidb_pairs.csv"
)

clinpgx = pd.read_csv(
    base / "clinpgx_individual_drug_evidence.csv"
)

audit = pd.read_csv(
    base / "clinpgx_single_vs_regimen_audit.csv"
)

conservative = pd.read_csv(
    base / "conservative_integrated_gene_drug_pairs.csv"
)

# --------------------------------------------------
# 2. Dataset size and uniqueness
# --------------------------------------------------

print("\n1. DATASET COUNTS")
print("-" * 75)

print("Integrated pairs:", len(integrated))
print("DGIdb pairs:", len(dgidb))
print("ClinPGx evidence rows:", len(clinpgx))
print("ClinPGx unique gene-drug pairs:", len(audit))
print("Conservative integrated pairs:", len(conservative))

checks.append(check(
    len(integrated) == 1050,
    "Integrated dataset contains 1,050 pairs"
))

checks.append(check(
    len(dgidb) == 1040,
    "DGIdb dataset contains 1,040 pairs"
))

checks.append(check(
    len(audit) == 34,
    "ClinPGx audit contains 34 unique pairs"
))

keys = ["Gene_Symbol", "Drug_Normalized"]

checks.append(check(
    not integrated.duplicated(keys).any(),
    "No duplicate integrated gene-drug pairs"
))

checks.append(check(
    not audit.duplicated(keys).any(),
    "No duplicate ClinPGx audit pairs"
))

# --------------------------------------------------
# 3. Integration arithmetic
# --------------------------------------------------

print("\n2. INTEGRATION VALIDATION")
print("-" * 75)

overlap = integrated[
    integrated["Has_DGIdb_Evidence"].fillna(False)
    & integrated["Has_ClinPGx_Evidence"].fillna(False)
]

print("DGIdb pairs:", len(dgidb))
print("ClinPGx pairs:", len(audit))
print("Shared pairs:", len(overlap))
print("Integrated pairs:", len(integrated))

checks.append(check(
    len(dgidb) + len(audit) - len(overlap) == len(integrated),
    "Integration arithmetic is consistent"
))

checks.append(check(
    len(overlap) == 24,
    "DGIdb–ClinPGx overlap equals 24 pairs"
))

# --------------------------------------------------
# 4. Evidence provenance validation
# --------------------------------------------------

print("\n3. EVIDENCE PROVENANCE")
print("-" * 75)

print("\nEvidence categories:")
print(integrated["ClinPGx_Evidence_Category"].value_counts())

single_count = int(
    integrated["Has_Single_Drug_ClinPGx_Evidence"].sum()
)

regimen_count = int(
    integrated["Has_Regimen_Derived_ClinPGx_Evidence"].sum()
)

print("\nPairs with single-drug evidence:", single_count)
print("Pairs with regimen-derived evidence:", regimen_count)

checks.append(check(
    single_count == 13,
    "13 pairs have single-drug ClinPGx evidence"
))

checks.append(check(
    regimen_count == 26,
    "26 pairs have regimen-derived ClinPGx evidence"
))

checks.append(check(
    len(conservative) == 1040,
    "Conservative integrated dataset contains 1,040 pairs"
))

# --------------------------------------------------
# 5. Network validation
# --------------------------------------------------

print("\n4. NETWORK VALIDATION")
print("-" * 75)

networks = {
    "comprehensive": (
        base / "comprehensive_network.graphml",
        1050
    ),
    "conservative": (
        base / "conservative_network.graphml",
        1040
    )
}

for name, (filepath, expected_edges) in networks.items():

    G = nx.read_graphml(filepath)

    print(f"\n{name.upper()}")
    print("Nodes:", G.number_of_nodes())
    print("Edges:", G.number_of_edges())
    print("Connected components:",
          nx.number_connected_components(G))
    print("Bipartite:", nx.is_bipartite(G))

    checks.append(check(
        G.number_of_edges() == expected_edges,
        f"{name} network has {expected_edges} edges"
    ))

    checks.append(check(
        nx.is_bipartite(G),
        f"{name} network is bipartite"
    ))

# --------------------------------------------------
# 6. Missing values
# --------------------------------------------------

print("\n5. MISSING DATA CHECK")
print("-" * 75)

for column in keys:
    missing = integrated[column].isna().sum()

    print(f"{column}: {missing} missing values")

    checks.append(check(
        missing == 0,
        f"No missing values in {column}"
    ))

# --------------------------------------------------
# 7. Final summary
# --------------------------------------------------

print("\n" + "=" * 75)
print("FINAL AUDIT SUMMARY")
print("=" * 75)

passed = sum(checks)
failed = len(checks) - passed

print("Checks passed:", passed)
print("Checks failed:", failed)

summary = pd.DataFrame({
    "Metric": [
        "Integrated pairs",
        "DGIdb pairs",
        "ClinPGx unique pairs",
        "Shared pairs",
        "Single-drug ClinPGx pairs",
        "Regimen-derived ClinPGx pairs",
        "Conservative integrated pairs",
        "Checks passed",
        "Checks failed"
    ],
    "Value": [
        len(integrated),
        len(dgidb),
        len(audit),
        len(overlap),
        single_count,
        regimen_count,
        len(conservative),
        passed,
        failed
    ]
})

summary.to_csv(
    base / "final_data_integrity_audit.csv",
    index=False
)

print("\nSaved:")
print("results/tables/final_data_integrity_audit.csv")

if failed == 0:
    print("\nALL CHECKS PASSED")
else:
    print("\nATTENTION: SOME CHECKS FAILED")
    print("Investigate failed checks before manuscript preparation.")

