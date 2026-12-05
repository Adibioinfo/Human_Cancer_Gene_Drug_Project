import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

TABLES = Path("results/tables")
FIGURES = Path("results/figures")

FIGURES.mkdir(parents=True, exist_ok=True)

# Load integrated data
matched = pd.read_csv(
    TABLES / "integrated_gene_drug_evidence.csv"
)

status = pd.read_csv(
    TABLES / "dgidb_pairs_with_clinpgx_status.csv"
)

# ------------------------------------------------
# 1. Unique gene-drug pair-level evidence table
# ------------------------------------------------

def unique_values(series):
    values = series.dropna().astype(str).unique()
    return "; ".join(sorted(values))

pair_summary = (
    matched.groupby(
        ["Gene_Symbol", "Drug_Normalized"],
        dropna=False
    )
    .agg(
        DGIdb_Drug=("Drug_DGIdb", "first"),
        ClinPGx_Drug=("Drug_ClinPGx", "first"),
        Interaction_Types=("Interaction_Types", unique_values),
        Evidence_Sources=("Evidence_Sources", unique_values),
        Total_ClinPGx_Records=("Evidence_Type", "size"),
        Variant_Records=(
            "Evidence_Type",
            lambda x: (x == "ClinPGx_Variant").sum()
        ),
        Clinical_Records=(
            "Evidence_Type",
            lambda x: (x == "ClinPGx_Clinical").sum()
        ),
        Positive_Variant_Records=(
            "Association_Status",
            lambda x: (x == "Positive").sum()
        ),
        Negative_Variant_Records=(
            "Association_Status",
            lambda x: (x == "Negative").sum()
        ),
        Unique_Variants=("Variant", "nunique"),
        Unique_DOIs=("DOI", "nunique")
    )
    .reset_index()
)

pair_summary.to_csv(
    TABLES / "integrated_gene_drug_pair_level_summary.csv",
    index=False
)

# ------------------------------------------------
# 2. Gene-wise matched and unmatched pairs
# ------------------------------------------------

coverage = (
    status.groupby("Gene_Symbol")
    .agg(
        Total_DGIdb_Pairs=("Drug", "count"),
        Matched_Pairs=("ClinPGx_Match", "sum")
    )
    .reset_index()
)

coverage["Unmatched_Pairs"] = (
    coverage["Total_DGIdb_Pairs"] -
    coverage["Matched_Pairs"]
)

coverage.to_csv(
    TABLES / "gene_wise_evidence_coverage.csv",
    index=False
)

# ------------------------------------------------
# 3. Evidence type by gene
# ------------------------------------------------

evidence_gene = (
    matched.groupby(
        ["Gene_Symbol", "Evidence_Type"]
    )
    .size()
    .unstack(fill_value=0)
)

evidence_gene.to_csv(
    TABLES / "evidence_type_by_gene.csv"
)

# ------------------------------------------------
# 4. Positive and negative variant records by gene
# ------------------------------------------------

variant = matched[
    matched["Evidence_Type"] == "ClinPGx_Variant"
]

association_gene = (
    variant.groupby(
        ["Gene_Symbol", "Association_Status"]
    )
    .size()
    .unstack(fill_value=0)
)

association_gene.to_csv(
    TABLES / "integrated_variant_associations_by_gene.csv"
)

# ------------------------------------------------
# 5. Figure: Gene-wise evidence coverage
# ------------------------------------------------

coverage_plot = coverage.set_index("Gene_Symbol")

coverage_plot[
    ["Matched_Pairs", "Unmatched_Pairs"]
].plot(
    kind="bar",
    stacked=True,
    figsize=(9, 6)
)

plt.title("DGIdb Gene-Drug Pairs with ClinPGx Evidence Coverage")
plt.xlabel("Gene")
plt.ylabel("Number of Gene-Drug Pairs")
plt.xticks(rotation=0)
plt.legend(title="Evidence Status")
plt.tight_layout()

plt.savefig(
    FIGURES / "integrated_evidence_coverage.png",
    dpi=300
)

plt.close()

# ------------------------------------------------
# 6. Figure: Evidence types by gene
# ------------------------------------------------

evidence_gene.plot(
    kind="bar",
    figsize=(9, 6)
)

plt.title("ClinPGx Evidence Types Across Cancer-Associated Genes")
plt.xlabel("Gene")
plt.ylabel("Number of Evidence Records")
plt.xticks(rotation=0)
plt.legend(title="Evidence Type")
plt.tight_layout()

plt.savefig(
    FIGURES / "integrated_evidence_types_by_gene.png",
    dpi=300
)

plt.close()

# ------------------------------------------------
# 7. Figure: Positive and negative variant evidence
# ------------------------------------------------

association_gene.plot(
    kind="bar",
    figsize=(9, 6)
)

plt.title("Positive and Negative Variant Associations")
plt.xlabel("Gene")
plt.ylabel("Number of Variant Annotation Records")
plt.xticks(rotation=0)
plt.legend(title="Association Status")
plt.tight_layout()

plt.savefig(
    FIGURES / "integrated_variant_associations.png",
    dpi=300
)

plt.close()

# ------------------------------------------------
# 8. Print results
# ------------------------------------------------

print("\nINTEGRATED RESEARCH TABLES COMPLETED")
print("=" * 65)

print("\nUNIQUE GENE-DRUG PAIRS")
print(len(pair_summary))

print("\nGENE-WISE COVERAGE")
print(coverage.to_string(index=False))

print("\nEVIDENCE TYPES BY GENE")
print(evidence_gene)

print("\nVARIANT ASSOCIATIONS BY GENE")
print(association_gene)

print("\nGENERATED TABLES")

for file in [
    "integrated_gene_drug_pair_level_summary.csv",
    "gene_wise_evidence_coverage.csv",
    "evidence_type_by_gene.csv",
    "integrated_variant_associations_by_gene.csv"
]:
    print(TABLES / file)

print("\nGENERATED FIGURES")

for file in [
    "integrated_evidence_coverage.png",
    "integrated_evidence_types_by_gene.png",
    "integrated_variant_associations.png"
]:
    print(FIGURES / file)

print("\nSTEP 13 COMPLETED")
