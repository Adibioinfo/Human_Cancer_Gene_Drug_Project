from pathlib import Path
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
TABLES = BASE / "results" / "tables"

FILES = {
    "variant": TABLES / "variant_drug_components.csv",
    "clinical": TABLES / "clinical_drug_components.csv",
}

DRUG_CLASSES = {
    "alkylating agents",
    "platinum compounds",
    "antineoplastic agents",
    "egfr inhibitors",
    "topoisomerase i inhibitors",
}

TREATMENT_MODALITIES = {
    "radiotherapy",
}


def classify_component(value):
    name = str(value).strip().lower()

    if name in DRUG_CLASSES:
        return "Drug_Class"

    if name in TREATMENT_MODALITIES:
        return "Treatment_Modality"

    return "Individual_Drug"


def main():
    for label, filepath in FILES.items():

        if not filepath.exists():
            raise FileNotFoundError(filepath)

        df = pd.read_csv(filepath)

        if "Drug_Component" not in df.columns:
            raise ValueError(
                f"Drug_Component column missing in {filepath}"
            )

        df["Component_Type"] = (
            df["Drug_Component"].apply(classify_component)
        )

        classified_file = (
            TABLES / f"{label}_components_classified.csv"
        )

        individual_file = (
            TABLES / f"{label}_individual_drugs.csv"
        )

        other_file = (
            TABLES / f"{label}_classes_and_modalities.csv"
        )

        individual = df[
            df["Component_Type"] == "Individual_Drug"
        ].copy()

        other = df[
            df["Component_Type"] != "Individual_Drug"
        ].copy()

        df.to_csv(classified_file, index=False)
        individual.to_csv(individual_file, index=False)
        other.to_csv(other_file, index=False)

        print(f"\n{label.upper()} DATASET")
        print("-" * 55)
        print("Total records:", len(df))
        print("Individual-drug records:", len(individual))
        print("Class/modality records:", len(other))
        print("\nClassification:")
        print(df["Component_Type"].value_counts())

    print("\nClinPGx component preparation completed.")


if __name__ == "__main__":
    main()
