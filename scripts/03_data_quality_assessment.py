import pandas as pd
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent

INPUT = BASE / "data/processed/drug_gene_interactions.csv"
OUT = BASE / "results/tables"

OUT.mkdir(parents=True, exist_ok=True)

print("\nDRUG-GENE DATA QUALITY ASSESSMENT")
print("=" * 55)

# Load dataset
df = pd.read_csv(INPUT)

# Basic cleaning
df["Gene"] = df["Gene"].fillna("").str.strip().str.upper()
df["Drug"] = df["Drug"].fillna("").str.strip()

df["Interaction_Types"] = (
    df["Interaction_Types"].fillna("").str.strip()
)

df["Evidence_Sources"] = (
    df["Evidence_Sources"].fillna("").str.strip()
)

# Remove records without gene or drug names
df = df[
    (df["Gene"] != "") &
    (df["Drug"] != "")
].copy()

# Identify duplicate gene-drug pairs
duplicate_pairs = df.duplicated(
    subset=["Gene", "Drug"]
).sum()

# Create unique gene-drug dataset
unique_pairs = df.drop_duplicates(
    subset=["Gene", "Drug"]
).copy()

# Save cleaned dataset
unique_pairs.to_csv(
    OUT / "unique_gene_drug_pairs.csv",
    index=False
)

# Gene-wise summary
gene_summary = unique_pairs.groupby("Gene").agg(
    Unique_Drugs=("Drug", "nunique"),
    Gene_Drug_Pairs=("Drug", "count"),
    Classified_Interactions=(
        "Interaction_Types",
        lambda x: (x.str.len() > 0).sum()
    ),
    With_Evidence_Source=(
        "Evidence_Sources",
        lambda x: (x.str.len() > 0).sum()
    )
).reset_index()

gene_summary.to_csv(
    OUT / "gene_interaction_summary.csv",
    index=False
)

# Interaction type summary
type_records = []

for _, row in unique_pairs.iterrows():

    types = [
        x.strip()
        for x in row["Interaction_Types"].split(";")
        if x.strip()
    ]

    for interaction_type in types:

        type_records.append({
            "Gene": row["Gene"],
            "Drug": row["Drug"],
            "Interaction_Type": interaction_type
        })

type_df = pd.DataFrame(type_records)

if not type_df.empty:

    type_summary = type_df.groupby(
        ["Gene", "Interaction_Type"]
    ).size().reset_index(name="Count")

    type_summary.to_csv(
        OUT / "interaction_type_summary.csv",
        index=False
    )

# Evidence source summary
source_records = []

for _, row in unique_pairs.iterrows():

    sources = [
        x.strip()
        for x in row["Evidence_Sources"].split(";")
        if x.strip()
    ]

    for source in sources:

        source_records.append({
            "Gene": row["Gene"],
            "Drug": row["Drug"],
            "Evidence_Source": source
        })

source_df = pd.DataFrame(source_records)

if not source_df.empty:

    source_summary = source_df.groupby(
        "Evidence_Source"
    ).size().reset_index(name="Association_Count")

    source_summary = source_summary.sort_values(
        "Association_Count",
        ascending=False
    )

    source_summary.to_csv(
        OUT / "evidence_source_summary.csv",
        index=False
    )

# Missing classification assessment
missing_types = (
    unique_pairs["Interaction_Types"].str.len() == 0
).sum()

missing_sources = (
    unique_pairs["Evidence_Sources"].str.len() == 0
).sum()

# Print results
print("\nDATASET STATISTICS")

print("Original records:", len(df))
print("Unique gene-drug pairs:", len(unique_pairs))
print("Duplicate gene-drug records:", duplicate_pairs)
print("Unique drugs:", unique_pairs["Drug"].nunique())
print("Missing interaction classifications:", missing_types)
print("Missing evidence source fields:", missing_sources)

print("\nGENE-WISE SUMMARY")

print(gene_summary.to_string(index=False))

print("\nTOP 10 EVIDENCE SOURCES")

if not source_df.empty:
    print(source_summary.head(10).to_string(index=False))

print("\nFILES GENERATED")

print("unique_gene_drug_pairs.csv")
print("gene_interaction_summary.csv")
print("interaction_type_summary.csv")
print("evidence_source_summary.csv")

print("\nDATA QUALITY ASSESSMENT COMPLETED")
