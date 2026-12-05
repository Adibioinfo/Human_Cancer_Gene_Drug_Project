import requests
import pandas as pd
import time
from pathlib import Path
from datetime import datetime, timezone

# Project directories
BASE = Path(__file__).resolve().parent.parent

RAW = BASE / "data" / "raw"
PROCESSED = BASE / "data" / "processed"

RAW.mkdir(parents=True, exist_ok=True)
PROCESSED.mkdir(parents=True, exist_ok=True)

# Target genes
genes = ["EGFR", "TP53", "BRCA1", "ERBB2"]

API_URL = "https://dgidb.org/api/graphql"

query = """
query GeneInteractions($genes: [String!]!) {
  genes(names: $genes) {
    nodes {
      name
      interactions {
        drug {
          name
        }
        interactionTypes {
          type
        }
        sources {
          sourceDbName
        }
      }
    }
  }
}
"""

variables = {"genes": genes}

print("\nDGIdb DRUG-GENE INTERACTION RETRIEVAL")
print("=" * 55)

try:

    response = requests.post(
        API_URL,
        json={
            "query": query,
            "variables": variables
        },
        headers={"Content-Type": "application/json"},
        timeout=60
    )

    response.raise_for_status()

    result = response.json()

    if "errors" in result:
        raise ValueError(result["errors"])

    nodes = result["data"]["genes"]["nodes"]

    records = []

    for gene in nodes:

        gene_name = gene.get("name", "")

        print(f"\nProcessing gene: {gene_name}")

        for interaction in gene.get("interactions", []):

            drug = interaction.get("drug") or {}

            interaction_types = interaction.get(
                "interactionTypes", []
            )

            sources = interaction.get("sources", [])

            records.append({

                "Gene": gene_name,

                "Drug": drug.get("name", ""),

                "Interaction_Types": "; ".join(
                    item.get("type", "")
                    for item in interaction_types
                ),

                "Evidence_Sources": "; ".join(
                    item.get("sourceDbName", "")
                    for item in sources
                ),

                "Retrieval_Date_UTC": datetime.now(
                    timezone.utc
                ).isoformat()

            })

        time.sleep(0.2)

    df = pd.DataFrame(records)

    if df.empty:
        raise ValueError("No interactions returned.")

    df = df.drop_duplicates()

    output = PROCESSED / "drug_gene_interactions.csv"

    df.to_csv(output, index=False)

    print("\n" + "=" * 55)

    print("INTERACTION RETRIEVAL COMPLETED")

    print(f"Total interaction records: {len(df)}")

    print("\nInteractions by gene:")

    print(df.groupby("Gene").size())

    print("\nFirst 15 records:")

    print(df.head(15).to_string(index=False))

    print(f"\nSaved to: {output}")

except Exception as error:

    print("\nERROR:", error)

    print(
        "Check internet connectivity and DGIdb API availability."
    )
