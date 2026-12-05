#!/usr/bin/env python3

"""
Corrected DGIdb–ClinPGx evidence integration.

Inputs:
    results/tables/unique_gene_drug_pairs.csv
    results/tables/clinpgx_individual_drug_evidence.csv

Outputs:
    results/tables/corrected_dgidb_pairs.csv
    results/tables/corrected_clinpgx_evidence_with_dgidb_status.csv
    results/tables/corrected_matched_evidence.csv
    results/tables/corrected_unmatched_clinpgx_evidence.csv
    results/tables/corrected_integrated_gene_drug_pairs.csv
    results/tables/clinpgx_single_vs_regimen_audit.csv
    results/tables/integrated_pairs_with_regimen_classification.csv
    results/tables/conservative_clinpgx_gene_drug_pairs.csv
    results/tables/conservative_integrated_gene_drug_pairs.csv
"""

from pathlib import Path
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
TABLES = BASE / "results" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)

DGIDB_FILE = TABLES / "unique_gene_drug_pairs.csv"
CLINPGX_FILE = TABLES / "clinpgx_individual_drug_evidence.csv"


def normalize_drug(series):
    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .str.replace(r"[^a-z0-9]", "", regex=True)
    )


def association_status(value):
    if pd.isna(value):
        return "Unknown"

    value = str(value).strip().lower()

    if value in ["true", "1", "yes"]:
        return "Positive"

    if value in ["false", "0", "no"]:
        return "Negative"

    return "Unknown"


def to_bool(value):
    if pd.isna(value):
        return False

    return str(value).strip().lower() in ["true", "1", "yes"]


def main():

    if not DGIDB_FILE.exists():
        raise FileNotFoundError(DGIDB_FILE)

    if not CLINPGX_FILE.exists():
        raise FileNotFoundError(CLINPGX_FILE)

    dgidb = pd.read_csv(DGIDB_FILE)
    clinpgx = pd.read_csv(CLINPGX_FILE)

    # 1. Standardize identifiers
    dgidb["Gene_Symbol"] = (
        dgidb["Gene"].astype(str).str.upper().str.strip()
    )
    dgidb["Drug_Normalized"] = normalize_drug(dgidb["Drug"])

    clinpgx["Gene_Symbol"] = (
        clinpgx["Gene_Symbol"].astype(str).str.upper().str.strip()
    )
    clinpgx["Drug_Normalized"] = normalize_drug(
        clinpgx["Drug_Component"]
    )

    keys = ["Gene_Symbol", "Drug_Normalized"]

    # 2. Remove invalid identifiers
    dgidb = dgidb[
        dgidb[keys].notna().all(axis=1)
        & (dgidb["Drug_Normalized"] != "")
    ].copy()

    clinpgx = clinpgx[
        clinpgx[keys].notna().all(axis=1)
        & (clinpgx["Drug_Normalized"] != "")
    ].copy()

    # 3. Create unique DGIdb gene–drug pairs
    dgidb_pairs = (
        dgidb.groupby(keys, as_index=False)
        .agg(
            DGIdb_Drug=(
                "Drug",
                lambda x: "; ".join(sorted(set(x.astype(str))))
            ),
            Interaction_Types=(
                "Interaction_Types",
                lambda x: "; ".join(
                    sorted(set(x.dropna().astype(str)))
                )
            ),
            Evidence_Sources=(
                "Evidence_Sources",
                lambda x: "; ".join(
                    sorted(set(x.dropna().astype(str)))
                )
            )
        )
    )

    # 4. Classify ClinPGx association status
    clinpgx["Association_Status"] = (
        clinpgx["Is_Associated"].apply(association_status)
    )

    # 5. Match ClinPGx evidence against DGIdb
    clinpgx_evidence = clinpgx.merge(
        dgidb_pairs[keys].assign(DGIdb_Match=True),
        on=keys,
        how="left",
        validate="many_to_one"
    )

    clinpgx_evidence["DGIdb_Match"] = (
        clinpgx_evidence["DGIdb_Match"]
        .fillna(False)
        .astype(bool)
    )

    matched_evidence = clinpgx_evidence[
        clinpgx_evidence["DGIdb_Match"]
    ].copy()

    unmatched_evidence = clinpgx_evidence[
        ~clinpgx_evidence["DGIdb_Match"]
    ].copy()

    # 6. Summarize ClinPGx evidence by gene–drug pair
    clinpgx["Is_Multi_Drug_Regimen"] = (
        clinpgx["Is_Multi_Drug_Regimen"].apply(to_bool)
    )

    clinpgx_summary = (
        clinpgx.groupby(keys, as_index=False)
        .agg(
            ClinPGx_Evidence_Rows=("Evidence_Type", "size"),
            Variant_Evidence_Rows=(
                "Evidence_Type",
                lambda x: (x == "ClinPGx_Variant").sum()
            ),
            Clinical_Evidence_Rows=(
                "Evidence_Type",
                lambda x: (x == "ClinPGx_Clinical").sum()
            ),
            Positive_Records=(
                "Association_Status",
                lambda x: (x == "Positive").sum()
            ),
            Negative_Records=(
                "Association_Status",
                lambda x: (x == "Negative").sum()
            ),
            Unknown_Records=(
                "Association_Status",
                lambda x: (x == "Unknown").sum()
            ),
            Regimen_Derived_Rows=(
                "Is_Multi_Drug_Regimen",
                "sum"
            )
        )
    )

    # 7. Integrate DGIdb and ClinPGx
    integrated = dgidb_pairs.merge(
        clinpgx_summary,
        on=keys,
        how="outer",
        indicator=True,
        validate="one_to_one"
    )

    integrated["Has_DGIdb_Evidence"] = (
        integrated["_merge"].isin(["both", "left_only"])
    )

    integrated["Has_ClinPGx_Evidence"] = (
        integrated["_merge"].isin(["both", "right_only"])
    )

    integrated["Evidence_Overlap"] = (
        integrated["_merge"].eq("both")
    )

    integrated = integrated.drop(columns=["_merge"])

    # 8. Create single-drug versus regimen audit
    audit_source = clinpgx.copy()

    audit = (
        audit_source.groupby(keys)
        .agg(
            Total_Evidence_Rows=("Drug_Component", "size"),
            Single_Drug_Rows=(
                "Is_Multi_Drug_Regimen",
                lambda x: (~x).sum()
            ),
            Regimen_Derived_Rows=(
                "Is_Multi_Drug_Regimen",
                "sum"
            ),
            Positive_Rows=(
                "Is_Associated",
                lambda x: (
                    x.apply(association_status) == "Positive"
                ).sum()
            ),
            Negative_Rows=(
                "Is_Associated",
                lambda x: (
                    x.apply(association_status) == "Negative"
                ).sum()
            )
        )
        .reset_index()
    )

    def evidence_category(row):
        if (
            row["Single_Drug_Rows"] > 0
            and row["Regimen_Derived_Rows"] > 0
        ):
            return "Both single-drug and regimen-derived"

        if row["Single_Drug_Rows"] > 0:
            return "Single-drug evidence only"

        return "Regimen-derived evidence only"

    audit["Evidence_Category"] = audit.apply(
        evidence_category, axis=1
    )

    # 9. Add evidence provenance classification
    classified = integrated.rename(
        columns={
            "Regimen_Derived_Rows":
            "Integrated_Table_Regimen_Derived_Rows"
        }
    )

    result = classified.merge(
        audit,
        on=keys,
        how="left",
        validate="one_to_one"
    )

    result["Has_Single_Drug_ClinPGx_Evidence"] = (
        result["Single_Drug_Rows"].fillna(0) > 0
    )

    result["Has_Regimen_Derived_ClinPGx_Evidence"] = (
        result["Regimen_Derived_Rows"].fillna(0) > 0
    )

    result["ClinPGx_Evidence_Category"] = (
        result["Evidence_Category"].fillna(
            "No ClinPGx evidence"
        )
    )

    # 10. Create conservative datasets
    conservative_clinpgx = result[
        result["Has_Single_Drug_ClinPGx_Evidence"]
    ].copy()

    has_dgidb = (
        result["Has_DGIdb_Evidence"]
        .fillna(False)
        .astype(str)
        .str.lower()
        .isin(["true", "1", "yes"])
    )

    conservative_integrated = result[
        has_dgidb
        | result["Has_Single_Drug_ClinPGx_Evidence"]
    ].copy()

    # 11. Save all outputs
    outputs = {
        "corrected_dgidb_pairs.csv": dgidb_pairs,
        "corrected_clinpgx_evidence_with_dgidb_status.csv":
            clinpgx_evidence,
        "corrected_matched_evidence.csv": matched_evidence,
        "corrected_unmatched_clinpgx_evidence.csv":
            unmatched_evidence,
        "corrected_integrated_gene_drug_pairs.csv": integrated,
        "clinpgx_single_vs_regimen_audit.csv": audit,
        "integrated_pairs_with_regimen_classification.csv": result,
        "conservative_clinpgx_gene_drug_pairs.csv":
            conservative_clinpgx,
        "conservative_integrated_gene_drug_pairs.csv":
            conservative_integrated
    }

    for filename, dataframe in outputs.items():
        dataframe.to_csv(TABLES / filename, index=False)

    # 12. Report
    print("\nCORRECTED DGIDB–CLINPGX INTEGRATION")
    print("=" * 65)

    print("DGIdb unique pairs:", len(dgidb_pairs))
    print("ClinPGx component records:", len(clinpgx))
    print("ClinPGx unique pairs:", len(audit))
    print("Integrated pairs:", len(integrated))
    print("Shared DGIdb–ClinPGx pairs:",
          int(integrated["Evidence_Overlap"].sum()))
    print("Conservative integrated pairs:",
          len(conservative_integrated))

    print("\nClinPGx evidence categories:")
    print(audit["Evidence_Category"].value_counts())

    print("\nAll outputs saved successfully.")


if __name__ == "__main__":
    main()
