import requests
import pandas as pd
import json
import time

from pathlib import Path
from datetime import datetime, timezone

BASE = Path(__file__).resolve().parent.parent

RAW = BASE / "data/raw"
PROCESSED = BASE / "data/processed"
TABLES = BASE / "results/tables"

for folder in [RAW, PROCESSED, TABLES]:
    folder.mkdir(parents=True, exist_ok=True)

API = "https://api.clinpgx.org/v1"

genes = ["EGFR", "TP53", "BRCA1", "ERBB2"]

endpoints = [
    "clinicalAnnotation",
    "variantAnnotation"
]

def extract_names(items, field):

    if not isinstance(items, list):
        return ""

    values = []

    for item in items:

        if isinstance(item, dict):
            value = item.get(field, "")

            if value:
                values.append(str(value))

    return "; ".join(values)


def evidence_value(value):

    if isinstance(value, dict):
        return value.get("term", str(value))

    return str(value) if value else ""


records = []

print("\nCLINPGX PHARMACOGENOMIC DATA RETRIEVAL")
print("=" * 60)

for endpoint in endpoints:

    print(f"\nRetrieving: {endpoint}")

    for gene in genes:

        url = f"{API}/data/{endpoint}"

        params = {
            "location.genes.symbol": gene
        }

        try:

            response = requests.get(
                url,
                params=params,
                timeout=60
            )

            response.raise_for_status()

            result = response.json()

            # Preserve original API response
            raw_file = RAW / f"{gene}_{endpoint}.json"

            with open(raw_file, "w") as f:
                json.dump(result, f, indent=4)

            annotations = result.get("data", [])

            print(
                f"{gene}: {len(annotations)} "
                f"records retrieved"
            )

            for annotation in annotations:

                genes_found = extract_names(
                    annotation.get("relatedGenes", []),
                    "symbol"
                )

                drugs_found = extract_names(
                    annotation.get("relatedChemicals", []),
                    "name"
                )

                record = {

                    "Gene_Query": gene,

                    "Endpoint": endpoint,

                    "Annotation_ID": annotation.get(
                        "accessionId",
                        annotation.get("id", "")
                    ),

                    "Annotation_Name": annotation.get(
                        "name", ""
                    ),

                    "Associated_Genes": genes_found,

                    "Associated_Drugs": drugs_found,

                    "Evidence_Level": evidence_value(
                        annotation.get("levelOfEvidence", "")
                    ),

                    "Phenotype_Category": annotation.get(
                        "phenotypeCategory", ""
                    ),

                    "Retrieval_Date_UTC": datetime.now(
                        timezone.utc
                    ).isoformat(),

                    "Full_Annotation_JSON": json.dumps(
                        annotation
                    )
                }

                records.append(record)

            time.sleep(0.6)

        except Exception as error:

            print(
                f"ERROR: {gene} - {endpoint}: {error}"
            )

# Create output dataset
df = pd.DataFrame(records)

if not df.empty:

    df = df.drop_duplicates(
        subset=["Gene_Query", "Endpoint", "Annotation_ID"]
    )

    output = PROCESSED / "clinpgx_pharmacogenomic_annotations.csv"

    df.to_csv(output, index=False)

    summary = df.groupby(
        ["Gene_Query", "Endpoint"]
    ).size().reset_index(name="Annotation_Count")

    summary.to_csv(
        TABLES / "clinpgx_annotation_summary.csv",
        index=False
    )

    print("\n" + "=" * 60)

    print("RETRIEVAL SUMMARY")

    print(summary.to_string(index=False))

    print("\nTotal annotation records:", len(df))

    print("\nSaved files:")
    print(output)

    print(
        TABLES / "clinpgx_annotation_summary.csv"
    )

else:

    print("\nNo annotation records retrieved.")

print("\nPHARMACOGENOMIC RETRIEVAL COMPLETED")
