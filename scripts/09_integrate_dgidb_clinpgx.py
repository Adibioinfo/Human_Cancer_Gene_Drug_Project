import pandas as pd
import re
from pathlib import Path

BASE = Path(".")

# Input files
dgidb_file = BASE / "results/tables/unique_gene_drug_pairs.csv"
variant_file = BASE / "results/tables/variant_annotations_detailed.csv"
clinical_file = BASE / "results/tables/clinical_allele_phenotypes.csv"

# Output directory
OUT = BASE / "results/tables"
OUT.mkdir(parents=True, exist_ok=True)

# Gene name standardization
gene_map = {
    "epidermal growth factor receptor": "EGFR",
    "tumor protein p53": "TP53",
    "erb-b2 receptor tyrosine kinase 2": "ERBB2",
    "BRCA1 DNA repair associated": "BRCA1"
}

def normalize_gene(value):
    if pd.isna(value):
        return None

    value = str(value).strip()
    return gene_map.get(value.lower(), value.upper())


def normalize_drug(value):
    if pd.isna(value):
        return None

    value = str(value).strip().lower()

    # Remove punctuation and spaces for exact normalized matching
    value = re.sub(r"[^a-z0-9]", "", value)

    return value if value else None


# --------------------------------------------------
# 1. Load datasets
# --------------------------------------------------

dgidb = pd.read_csv(dgidb_file)
variant = pd.read_csv(variant_file)
clinical = pd.read_csv(clinical_file)

print("\nINTEGRATED GENE-DRUG EVIDENCE ANALYSIS")
print("=" * 65)

print("DGIdb unique pairs:", len(dgidb))
print("ClinPGx variant records:", len(variant))
print("ClinPGx clinical records:", len(clinical))


# --------------------------------------------------
# 2. Standardize DGIdb data
# --------------------------------------------------

dgidb["Gene_Symbol"] = dgidb["Gene"].apply(normalize_gene)
dgidb["Drug_Normalized"] = dgidb["Drug"].apply(normalize_drug)

dgidb = dgidb.dropna(
    subset=["Gene_Symbol", "Drug_Normalized"]
)


# --------------------------------------------------
# 3. Prepare ClinPGx variant evidence
# --------------------------------------------------

variant["Gene_Symbol"] = variant["Gene"].apply(normalize_gene)

variant["Association_Status"] = (
    variant["Is_Associated"]
    .astype(str)
    .str.lower()
    .map({
        "true": "Positive",
        "false": "Negative"
    })
    .fillna("Unclassified")
)

variant_records = []

for _, row in variant.iterrows():

    if pd.isna(row["Drug"]):
        continue

    # Some records contain multiple drugs
    drugs = str(row["Drug"]).split(";")

    for drug in drugs:

        drug = drug.strip()

        if not drug:
            continue

        variant_records.append({
            "Gene_Symbol": row["Gene_Symbol"],
            "Drug": drug,
            "Drug_Normalized": normalize_drug(drug),
            "Evidence_Type": "ClinPGx_Variant",
            "Variant": row["Variant"],
            "Genotype": row["Genotype"],
            "Association_Status": row["Association_Status"],
            "Phenotype": row["Phenotype"],
            "Evidence_Level": None,
            "Publication_Title": row["Publication_Title"],
            "PubMed_ID": row["PubMed_ID"],
            "DOI": row["DOI"]
        })

variant_evidence = pd.DataFrame(variant_records)


# --------------------------------------------------
# 4. Prepare ClinPGx clinical phenotype evidence
# --------------------------------------------------

clinical["Gene_Symbol"] = clinical["Gene"].apply(normalize_gene)

clinical_evidence = pd.DataFrame({
    "Gene_Symbol": clinical["Gene_Symbol"],
    "Drug": clinical["Drug"],
    "Drug_Normalized": clinical["Drug"].apply(normalize_drug),
    "Evidence_Type": "ClinPGx_Clinical",
    "Variant": clinical["Variant"],
    "Genotype": clinical["Genotype"],
    "Association_Status": "Clinical_Phenotype",
    "Phenotype": clinical["Phenotype"],
    "Evidence_Level": clinical["Evidence_Level"],
    "Publication_Title": clinical["Publication_Title"],
    "PubMed_ID": clinical["PubMed_ID"],
    "DOI": clinical["DOI"]
})

clinical_evidence = clinical_evidence.dropna(
    subset=["Gene_Symbol", "Drug_Normalized"]
)


# --------------------------------------------------
# 5. Combine ClinPGx evidence
# --------------------------------------------------

clinpgx = pd.concat(
    [variant_evidence, clinical_evidence],
    ignore_index=True
)

clinpgx = clinpgx.dropna(
    subset=["Gene_Symbol", "Drug_Normalized"]
)

print("\nTotal normalized ClinPGx drug-evidence records:",
      len(clinpgx))


# --------------------------------------------------
# 6. Match DGIdb with ClinPGx
# --------------------------------------------------

integrated = pd.merge(
    dgidb,
    clinpgx,
    on=["Gene_Symbol", "Drug_Normalized"],
    how="inner",
    suffixes=("_DGIdb", "_ClinPGx")
)

integrated.to_csv(
    OUT / "integrated_gene_drug_evidence.csv",
    index=False
)


# --------------------------------------------------
# 7. Create status table for all DGIdb pairs
# --------------------------------------------------

evidence_counts = (
    integrated.groupby(
        ["Gene_Symbol", "Drug_Normalized"]
    )
    .agg(
        ClinPGx_Evidence_Count=("Evidence_Type", "size"),
        Variant_Evidence_Count=(
            "Evidence_Type",
            lambda x: (x == "ClinPGx_Variant").sum()
        ),
        Clinical_Evidence_Count=(
            "Evidence_Type",
            lambda x: (x == "ClinPGx_Clinical").sum()
        )
    )
    .reset_index()
)

pair_status = pd.merge(
    dgidb,
    evidence_counts,
    on=["Gene_Symbol", "Drug_Normalized"],
    how="left"
)

count_columns = [
    "ClinPGx_Evidence_Count",
    "Variant_Evidence_Count",
    "Clinical_Evidence_Count"
]

pair_status[count_columns] = (
    pair_status[count_columns].fillna(0).astype(int)
)

pair_status["ClinPGx_Match"] = (
    pair_status["ClinPGx_Evidence_Count"] > 0
)

pair_status.to_csv(
    OUT / "dgidb_pairs_with_clinpgx_status.csv",
    index=False
)


# --------------------------------------------------
# 8. Identify ClinPGx evidence not matched to DGIdb
# --------------------------------------------------

dgidb_keys = set(
    zip(dgidb["Gene_Symbol"], dgidb["Drug_Normalized"])
)

clinpgx["DGIdb_Match"] = [
    (gene, drug) in dgidb_keys
    for gene, drug in zip(
        clinpgx["Gene_Symbol"],
        clinpgx["Drug_Normalized"]
    )
]

unmatched = clinpgx[
    clinpgx["DGIdb_Match"] == False
].copy()

unmatched.to_csv(
    OUT / "clinpgx_evidence_not_matched_to_dgidb.csv",
    index=False
)


# --------------------------------------------------
# 9. Gene-wise integration summary
# --------------------------------------------------

summary = (
    pair_status.groupby("Gene_Symbol")
    .agg(
        DGIdb_Pairs=("Drug", "count"),
        Pairs_With_ClinPGx_Evidence=("ClinPGx_Match", "sum"),
        Total_ClinPGx_Evidence=(
            "ClinPGx_Evidence_Count", "sum"
        )
    )
    .reset_index()
)

summary.to_csv(
    OUT / "integrated_gene_drug_summary.csv",
    index=False
)


# --------------------------------------------------
# 10. Print results
# --------------------------------------------------

print("\nINTEGRATION RESULTS")
print("=" * 65)

print("DGIdb pairs:", len(dgidb))
print("ClinPGx evidence records:", len(clinpgx))
print("Matched evidence records:", len(integrated))
print("DGIdb pairs with ClinPGx evidence:",
      pair_status["ClinPGx_Match"].sum())
print("Unmatched ClinPGx evidence records:", len(unmatched))

print("\nGENE-WISE INTEGRATION SUMMARY")
print(summary.to_string(index=False))

print("\nGENERATED FILES")

for filename in [
    "integrated_gene_drug_evidence.csv",
    "dgidb_pairs_with_clinpgx_status.csv",
    "clinpgx_evidence_not_matched_to_dgidb.csv",
    "integrated_gene_drug_summary.csv"
]:
    print(OUT / filename)

print("\nINTEGRATION COMPLETED SUCCESSFULLY")
