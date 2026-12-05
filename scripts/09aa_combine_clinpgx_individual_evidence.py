from pathlib import Path
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
TABLES = BASE / "results" / "tables"

VARIANT_FILE = TABLES / "variant_individual_drugs.csv"
CLINICAL_FILE = TABLES / "clinical_individual_drugs.csv"
OUTPUT_FILE = TABLES / "clinpgx_individual_drug_evidence.csv"

GENE_MAP = {
    "epidermal growth factor receptor": "EGFR",
    "tumor protein p53": "TP53",
    "erb-b2 receptor tyrosine kinase 2": "ERBB2",
    "breast cancer 1": "BRCA1",
}


def main():
    for filepath in [VARIANT_FILE, CLINICAL_FILE]:
        if not filepath.exists():
            raise FileNotFoundError(filepath)

    variant = pd.read_csv(VARIANT_FILE)
    clinical = pd.read_csv(CLINICAL_FILE)

    variant["Evidence_Type"] = "ClinPGx_Variant"
    clinical["Evidence_Type"] = "ClinPGx_Clinical"

    combined = pd.concat(
        [variant, clinical],
        ignore_index=True,
        sort=False
    )

    if "Gene" not in combined.columns:
        raise ValueError("Gene column missing")

    if "Drug_Component" not in combined.columns:
        raise ValueError("Drug_Component column missing")

    combined["Gene_Symbol"] = (
        combined["Gene"]
        .astype(str)
        .str.lower()
        .str.strip()
        .map(GENE_MAP)
    )

    combined["Drug_Normalized"] = (
        combined["Drug_Component"]
        .astype(str)
        .str.lower()
        .str.replace(r"[^a-z0-9]", "", regex=True)
    )

    combined.to_csv(OUTPUT_FILE, index=False)

    print("\nCLINPGX INDIVIDUAL-DRUG EVIDENCE")
    print("=" * 65)
    print("Variant records:", len(variant))
    print("Clinical records:", len(clinical))
    print("Combined records:", len(combined))
    print("Unique gene-drug pairs:", len(
        combined[["Gene_Symbol", "Drug_Normalized"]]
        .drop_duplicates()
    ))
    print("Unmapped gene records:", combined["Gene_Symbol"].isna().sum())
    print("Saved:", OUTPUT_FILE)


if __name__ == "__main__":
    main()
