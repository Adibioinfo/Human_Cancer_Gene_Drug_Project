import requests
import pandas as pd
import json
import time
from pathlib import Path
from datetime import datetime, timezone

# Project directories
BASE = Path(__file__).resolve().parent.parent
RAW = BASE / "data" / "raw"
PROCESSED = BASE / "data" / "processed"

RAW.mkdir(parents=True, exist_ok=True)
PROCESSED.mkdir(parents=True, exist_ok=True)

# Target human cancer-associated genes
genes = {
    "EGFR": "1956",
    "TP53": "7157",
    "BRCA1": "672",
    "ERBB2": "2064"
}

BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

records = []

print("\nHUMAN CANCER GENE RETRIEVAL")
print("=" * 50)

for symbol, gene_id in genes.items():

    print(f"Retrieving {symbol} (NCBI Gene ID: {gene_id})")

    params = {
        "db": "gene",
        "id": gene_id,
        "retmode": "json",
        "tool": "HumanCancerGeneDrugProject"
    }

    try:
        response = requests.get(
            BASE_URL,
            params=params,
            timeout=30
        )

        response.raise_for_status()
        data = response.json()

        # Preserve original response
        with open(RAW / f"{symbol}_NCBI.json", "w") as f:
            json.dump(data, f, indent=4)

        result = data["result"][gene_id]

        records.append({
            "Gene_Symbol": symbol,
            "NCBI_Gene_ID": gene_id,
            "Official_Name": result.get("description", ""),
            "Chromosome": result.get("chromosome", ""),
            "Map_Location": result.get("maplocation", ""),
            "Aliases": "; ".join(result.get("otheraliases", []))
                       if isinstance(result.get("otheraliases"), list)
                       else result.get("otheraliases", ""),
            "Gene_Summary": result.get("summary", ""),
            "NCBI_URL": f"https://www.ncbi.nlm.nih.gov/gene/{gene_id}",
            "Retrieval_Date_UTC": datetime.now(
                timezone.utc
            ).isoformat()
        })

        print(f"SUCCESS: {symbol}")
        time.sleep(0.4)

    except Exception as error:
        print(f"ERROR retrieving {symbol}: {error}")

# Create dataset
df = pd.DataFrame(records)

output_file = PROCESSED / "human_cancer_gene_information.csv"

df.to_csv(output_file, index=False)

print("\n" + "=" * 50)
print("RETRIEVAL COMPLETED")
print("=" * 50)

print(df[[
    "Gene_Symbol",
    "NCBI_Gene_ID",
    "Official_Name",
    "Chromosome"
]].to_string(index=False))

print(f"\nRecords retrieved: {len(df)}")
print(f"Output saved: {output_file}")

if len(df) != len(genes):
    print("\nWARNING: Some gene records were not retrieved.")
else:
    print("\nAll four target gene records retrieved successfully.")
