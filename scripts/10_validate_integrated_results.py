import pandas as pd
from pathlib import Path

BASE = Path("results/tables")

matched = pd.read_csv(
    BASE / "integrated_gene_drug_evidence.csv"
)

status = pd.read_csv(
    BASE / "dgidb_pairs_with_clinpgx_status.csv"
)

unmatched = pd.read_csv(
    BASE / "clinpgx_evidence_not_matched_to_dgidb.csv"
)

print("\nINTEGRATION VALIDATION REPORT")
print("=" * 70)

# 1. Number of unique matched pairs
unique_pairs = matched[
    ["Gene_Symbol", "Drug_Normalized"]
].drop_duplicates()

print("\n1. UNIQUE MATCHED GENE-DRUG PAIRS")
print(len(unique_pairs))

print(unique_pairs.to_string(index=False))

# 2. Evidence types
print("\n2. EVIDENCE TYPE DISTRIBUTION")

print(
    matched["Evidence_Type"]
    .value_counts()
    .to_string()
)

# 3. Positive and negative associations
print("\n3. VARIANT ASSOCIATION DISTRIBUTION")

variant_data = matched[
    matched["Evidence_Type"] == "ClinPGx_Variant"
]

print(
    variant_data["Association_Status"]
    .value_counts(dropna=False)
    .to_string()
)

# 4. Matched drugs by gene
print("\n4. MATCHED DRUGS BY GENE")

for gene, group in matched.groupby("Gene_Symbol"):

    drugs = sorted(group["Drug_ClinPGx"].dropna().unique())

    print(f"\n{gene}:")
    for drug in drugs:
        print("  -", drug)

# 5. DGIdb interaction types
print("\n5. DGIdb INTERACTION TYPES IN MATCHED RECORDS")

print(
    matched["Interaction_Types"]
    .value_counts(dropna=False)
    .to_string()
)

# 6. Unmatched ClinPGx records
print("\n6. UNMATCHED CLINPGx RECORDS")

print("Total:", len(unmatched))

print(
    unmatched.groupby(
        ["Gene_Symbol", "Evidence_Type"]
    ).size().to_string()
)

# 7. Summary
print("\n7. MATCH STATUS")

print("Total DGIdb pairs:", len(status))

print(
    "Pairs with ClinPGx evidence:",
    status["ClinPGx_Match"].sum()
)

print(
    "Pairs without ClinPGx evidence:",
    (~status["ClinPGx_Match"]).sum()
)

print("\nVALIDATION REPORT COMPLETED")
