import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

BASE = Path(".")
TABLES = BASE / "results/tables"
FIGURES = BASE / "results/figures"

FIGURES.mkdir(parents=True, exist_ok=True)

# Load data
association = pd.read_csv(
    TABLES / "variant_association_summary.csv",
    index_col=0
)

drug = pd.read_csv(
    TABLES / "variant_drug_frequency.csv"
)

variants = pd.read_csv(
    TABLES / "unique_variants_by_gene.csv"
)

clinical = pd.read_csv(
    TABLES / "clinical_phenotype_drug_summary.csv"
)

# Figure 1: Positive and negative associations
association[["Positive", "Negative"]].plot(
    kind="bar",
    figsize=(9, 6)
)

plt.title("Pharmacogenomic Variant Associations by Gene")
plt.xlabel("Cancer-associated Gene")
plt.ylabel("Number of Annotations")
plt.xticks(rotation=0)
plt.legend(title="Association")
plt.tight_layout()

plt.savefig(
    FIGURES / "variant_associations_by_gene.png",
    dpi=300
)
plt.close()

# Figure 2: Top 15 drugs
top_drugs = drug.head(15).sort_values("Annotation_Count")

plt.figure(figsize=(10, 7))

plt.barh(
    top_drugs["Drug"],
    top_drugs["Annotation_Count"]
)

plt.title("Top 15 Drugs in Pharmacogenomic Variant Annotations")
plt.xlabel("Number of Annotations")
plt.ylabel("Drug")

plt.tight_layout()

plt.savefig(
    FIGURES / "top_15_pharmacogenomic_drugs.png",
    dpi=300
)
plt.close()

# Figure 3: Unique variants by gene
plt.figure(figsize=(8, 5))

plt.bar(
    variants["Gene"],
    variants["Unique_Variants"]
)

plt.title("Unique Pharmacogenomic Variants by Gene")
plt.xlabel("Gene")
plt.ylabel("Number of Unique Variants")

plt.tight_layout()

plt.savefig(
    FIGURES / "unique_variants_by_gene.png",
    dpi=300
)
plt.close()

# Figure 4: Clinical phenotype records by gene
clinical_gene = (
    clinical.groupby("Gene_Symbol")["Clinical_Phenotype_Count"]
    .sum()
    .sort_values(ascending=False)
)

plt.figure(figsize=(8, 5))

plt.bar(
    clinical_gene.index,
    clinical_gene.values
)

plt.title("Clinical Pharmacogenomic Phenotype Records by Gene")
plt.xlabel("Gene")
plt.ylabel("Number of Records")

plt.tight_layout()

plt.savefig(
    FIGURES / "clinical_phenotypes_by_gene.png",
    dpi=300
)
plt.close()

print("\nVISUALIZATION COMPLETED")

for file in FIGURES.glob("*.png"):
    print(file)
