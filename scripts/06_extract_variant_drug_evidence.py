import json
import pandas as pd

from pathlib import Path

BASE = Path(__file__).resolve().parent.parent

RAW = BASE / "data/raw"
TABLES = BASE / "results/tables"

TABLES.mkdir(parents=True, exist_ok=True)


def get_names(items):

    if isinstance(items, dict):
        items = [items]

    if not isinstance(items, list):
        return ""

    names = []

    for item in items:

        if isinstance(item, dict):

            name = (
                item.get("name")
                or item.get("symbol")
                or item.get("term")
                or item.get("displayName")
            )

            if name:
                names.append(str(name))

    return "; ".join(sorted(set(names)))


def get_gene(location):

    if not isinstance(location, dict):
        return ""

    genes = location.get("genes", [])

    return get_names(genes)


def get_publication(literature):

    if not isinstance(literature, dict):
        return "", "", ""

    title = literature.get("title", "")

    pmid = ""
    doi = ""

    for reference in literature.get("crossReferences", []):

        if reference.get("resource") == "PubMed":
            pmid = reference.get("resourceId", "")

        elif reference.get("resource") == "DOI":
            doi = reference.get("resourceId", "")

    return title, pmid, doi


clinical_records = []
variant_records = []

files = list(RAW.glob("*_clinicalAnnotation.json"))
files += list(RAW.glob("*_variantAnnotation.json"))

print("\nDETAILED PHARMACOGENOMIC EVIDENCE EXTRACTION")
print("=" * 65)

for file in files:

    gene_query = file.name.split("_")[0]

    endpoint = (
        "clinical"
        if "clinicalAnnotation" in file.name
        else "variant"
    )

    with open(file) as f:
        data = json.load(f)

    annotations = data.get("data", [])

    print(f"{gene_query}: {endpoint}: {len(annotations)} records")

    for annotation in annotations:

        location = annotation.get("location", {})

        variant_id = (
            location.get("displayName", "")
            if isinstance(location, dict)
            else ""
        )

        gene_symbol = get_gene(location) or gene_query

        chemicals = get_names(
            annotation.get("relatedChemicals", [])
        )

        title, pmid, doi = get_publication(
            annotation.get("literature", {})
        )

        if endpoint == "clinical":

            level = annotation.get(
                "levelOfEvidence", {}
            )

            if isinstance(level, dict):
                level = level.get("term", "")

            phenotypes = annotation.get(
                "allelePhenotypes", []
            )

            if not phenotypes:
                phenotypes = [{}]

            for phenotype in phenotypes:

                clinical_records.append({

                    "Gene": gene_symbol,
                    "Variant": variant_id,

                    "Accession_ID": annotation.get(
                        "accessionId", ""
                    ),

                    "Drug": chemicals,

                    "Genotype": phenotype.get(
                        "allele", ""
                    ),

                    "Phenotype": phenotype.get(
                        "phenotype", ""
                    ),

                    "Limited_Evidence": phenotype.get(
                        "limitedEvidence", ""
                    ),

                    "Evidence_Level": level,

                    "Annotation_Name": annotation.get(
                        "name", ""
                    ),

                    "Publication_Title": title,
                    "PubMed_ID": pmid,
                    "DOI": doi

                })

        else:

            significance = annotation.get(
                "significance", ""
            )

            if isinstance(significance, dict):
                significance = significance.get(
                    "term", ""
                )

            variant_records.append({

                "Gene": gene_symbol,

                "Variant": variant_id,

                "Accession_ID": annotation.get(
                    "accessionId", ""
                ),

                "Genotype": annotation.get(
                    "alleleGenotype", ""
                ),

                "Comparison": annotation.get(
                    "comparison", ""
                ),

                "Drug": chemicals,

                "Is_Associated": annotation.get(
                    "isAssociated", ""
                ),

                "Phenotype": annotation.get(
                    "sentence",
                    annotation.get("description", "")
                ),

                "Significance": significance,

                "Phenotype_Categories": get_names(
                    annotation.get(
                        "phenotypeCategories", []
                    )
                ),

                "Publication_Title": title,
                "PubMed_ID": pmid,
                "DOI": doi

            })


# Save clinical allele phenotype dataset

clinical_df = pd.DataFrame(clinical_records)

clinical_output = (
    TABLES / "clinical_allele_phenotypes.csv"
)

clinical_df.to_csv(
    clinical_output,
    index=False
)


# Save detailed variant dataset

variant_df = pd.DataFrame(variant_records)

variant_output = (
    TABLES / "variant_annotations_detailed.csv"
)

variant_df.to_csv(
    variant_output,
    index=False
)


print("\n" + "=" * 65)

print("EXTRACTION COMPLETED")

print("\nClinical phenotype records:", len(clinical_df))
print("Variant annotation records:", len(variant_df))

print("\nCLINICAL ANNOTATIONS BY GENE")

if not clinical_df.empty:
    print(
        clinical_df.groupby("Gene").size()
    )

print("\nVARIANT ANNOTATIONS BY GENE")

if not variant_df.empty:
    print(
        variant_df.groupby("Gene").size()
    )

print("\nGENERATED FILES")

print(clinical_output)
print(variant_output)

print("\nPHARMACOGENOMIC EXTRACTION COMPLETED")
