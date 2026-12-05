from pathlib import Path
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
TABLES = BASE / "results" / "tables"

FILES = {
    "variant": TABLES / "variant_annotations_detailed.csv",
    "clinical": TABLES / "clinical_allele_phenotypes.csv",
}


def expand_drug_components(df, label):
    if "Drug" not in df.columns:
        raise ValueError(
            f"'Drug' column missing from {label} dataset"
        )

    expanded = []

    for _, row in df.iterrows():
        original = row["Drug"]

        if pd.isna(original):
            continue

        original = str(original).strip()

        components = [
            item.strip()
            for item in original.split(";")
            if item.strip()
        ]

        for component in components:
            record = row.to_dict()
            record["Original_Drug_Regimen"] = original
            record["Drug_Component"] = component
            record["Is_Multi_Drug_Regimen"] = len(components) > 1
            record["Number_of_Regimen_Components"] = len(components)

            expanded.append(record)

    return pd.DataFrame(expanded)


def main():
    for label, filepath in FILES.items():
        if not filepath.exists():
            raise FileNotFoundError(filepath)

        source = pd.read_csv(filepath)
        result = expand_drug_components(source, label)

        output = TABLES / f"{label}_drug_components.csv"
        result.to_csv(output, index=False)

        print(f"\n{label.upper()} DATASET")
        print("-" * 60)
        print("Original records:", len(source))
        print("Expanded component records:", len(result))
        print("Unique original regimens:", source["Drug"].nunique())
        print("Unique drug components:", result["Drug_Component"].nunique())
        print(
            "Multi-drug component records:",
            result["Is_Multi_Drug_Regimen"].sum()
        )
        print("Saved:", output)

    print("\nClinPGx drug-component extraction completed.")


if __name__ == "__main__":
    main()
