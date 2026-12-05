import pandas as pd
from pathlib import Path

BASE = Path(".")

clinical_file = BASE / "results/tables/clinical_allele_phenotypes.csv"
variant_file = BASE / "results/tables/variant_annotations_detailed.csv"

output_dir = BASE / "results/tables"
output_dir.mkdir(parents=True, exist_ok=True)

clinical = pd.read_csv(clinical_file)
variant = pd.read_csv(variant_file)

# Standardize gene names for reporting
gene_map = {
    "epidermal growth factor receptor": "EGFR",
    "tumor protein p53": "TP53",
    "erb-b2 receptor tyrosine kinase 2": "ERBB2",
    "BRCA1 DNA repair associated": "BRCA1"
}

clinical["Gene_Symbol"] = clinical["Gene"].map(gene_map)
variant["Gene_Symbol"] = variant["Gene"].map(gene_map)

# Convert association field into standardized categories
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

# 1. Variant annotation summary
variant_summary = variant.groupby(
    ["Gene_Symbol", "Association_Status"]
).size().unstack(fill_value=0)

variant_summary["Total_Annotations"] = variant_summary.sum(axis=1)

variant_summary.to_csv(
    output_dir / "variant_association_summary.csv"
)

# 2. Unique variants by gene
unique_variants = variant.groupby("Gene_Symbol")["Variant"].nunique()

unique_variants = unique_variants.reset_index()
unique_variants.columns = ["Gene", "Unique_Variants"]

unique_variants.to_csv(
    output_dir / "unique_variants_by_gene.csv",
    index=False
)

# 3. Drug frequency in variant annotations
drug_frequency = (
    variant.dropna(subset=["Drug"])
    .assign(Drug=variant["Drug"].str.split(";"))
    .explode("Drug")
)

drug_frequency["Drug"] = drug_frequency["Drug"].str.strip()

drug_frequency = (
    drug_frequency.groupby("Drug")
    .size()
    .reset_index(name="Annotation_Count")
    .sort_values("Annotation_Count", ascending=False)
)

drug_frequency.to_csv(
    output_dir / "variant_drug_frequency.csv",
    index=False
)

# 4. Clinical phenotype summary by gene and drug
clinical_summary = (
    clinical.groupby(["Gene_Symbol", "Drug"])
    .size()
    .reset_index(name="Clinical_Phenotype_Count")
    .sort_values("Clinical_Phenotype_Count", ascending=False)
)

clinical_summary.to_csv(
    output_dir / "clinical_phenotype_drug_summary.csv",
    index=False
)

# 5. Evidence level distribution
evidence_summary = (
    clinical.groupby("Evidence_Level")
    .size()
    .reset_index(name="Record_Count")
)

evidence_summary.to_csv(
    output_dir / "clinical_evidence_level_summary.csv",
    index=False
)

print("\nPHARMACOGENOMIC SUMMARY COMPLETED")
print("=" * 60)

print("\nVARIANT ASSOCIATION SUMMARY")
print(variant_summary)

print("\nUNIQUE VARIANTS BY GENE")
print(unique_variants.to_string(index=False))

print("\nTOP 15 DRUGS IN VARIANT ANNOTATIONS")
print(drug_frequency.head(15).to_string(index=False))

print("\nCLINICAL PHENOTYPE RECORDS BY GENE")
print(clinical["Gene_Symbol"].value_counts())

print("\nGENERATED FILES")

for file in [
    "variant_association_summary.csv",
    "unique_variants_by_gene.csv",
    "variant_drug_frequency.csv",
    "clinical_phenotype_drug_summary.csv",
    "clinical_evidence_level_summary.csv"
]:
    print(output_dir / file)
