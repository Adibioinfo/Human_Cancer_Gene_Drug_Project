# Integrated Bioinformatics Analysis of Human Cancer-Associated Genes and Anticancer Drug Interactions

## Research Team

**Authors:**
1. Adityaraj Dubey
2. Ritwisha Gupta
3. Nitin Wahi (Corresponding Author)

**Affiliation:** Uttar Pradesh Pandit Deen Dayal Upadhyaya Pashu Chikitsa Vigyan Vishwavidyalaya Evam Go-Anusandhan Sansthan, Mathura, Uttar Pradesh, India.

**Corresponding author:** Nitin Wahi  
**Email:** wahink@gmail.com

## 1. Project Overview

This project presents an integrated bioinformatics investigation of human cancer-associated genes, drug associations and pharmacogenomic evidence using publicly available biological databases.

The study integrates gene–drug association data from DGIdb with clinical and variant-level pharmacogenomic annotations from ClinPGx.

## 2. Research Objectives

- Retrieve and curate drug association information for selected human cancer-associated genes.
- Integrate gene–drug associations with pharmacogenomic evidence.
- Distinguish single-drug evidence from regimen-derived evidence.
- Construct comprehensive and conservative gene–drug networks.
- Investigate network topology, connectivity and pairwise drug-label overlap.
- Generate reproducible research tables and publication figures.
- Preserve evidence provenance and uncertainty.

## 3. Target Genes

| Gene | NCBI Gene ID |
|---|---:|
| EGFR | 1956 |
| TP53 | 7157 |
| BRCA1 | 672 |
| ERBB2 | 2064 |

## 4. Data Sources

Data retrieval date: **4 December 2026**.

| Database | Information |
|---|---|
| NCBI Gene | Human gene information |
| DGIdb | Gene–drug associations |
| ClinPGx | Clinical and variant pharmacogenomic annotations |

Raw API responses are preserved in `data/raw/`. Processed datasets are available in `data/processed/`.

## 5. Computational Workflow

The primary corrected publication workflow comprises:

1. Gene and drug association retrieval.
2. ClinPGx drug-component extraction.
3. Individual-drug and regimen evidence classification.
4. Combination of clinical and variant-level evidence.
5. Corrected full outer join of DGIdb and ClinPGx evidence.
6. Generation of comprehensive and conservative datasets.
7. Bipartite network construction and quality control.
8. Network topology and connectivity analysis.
9. Publication figure generation.
10. Data integrity auditing.
11. Manuscript table generation.
12. Additional network visualization.

### Important scripts

| Script | Purpose |
|---|---|
| `01_retrieve_human_genes.py` | Gene retrieval |
| `02_retrieve_drug_interactions.py` | DGIdb retrieval |
| `05_retrieve_pharmacogenomic_data.py` | ClinPGx retrieval |
| `09_extract_clinpgx_drug_components.py` | Drug-component extraction |
| `09a_prepare_clinpgx_individual_drugs.py` | Drug evidence classification |
| `09aa_combine_clinpgx_individual_evidence.py` | ClinPGx evidence combination |
| `09b_corrected_evidence_integration.py` | Corrected evidence integration |
| `15_build_comprehensive_conservative_networks.py` | Network construction |
| `16_network_quality_control.py` | Network quality control |
| `17_network_topology_analysis.py` | Topology analysis |
| `18_bipartite_centrality.py` | Connectivity analysis |
| `19_publication_figures.py` | Publication figures |
| `20_final_data_integrity_audit.py` | Integrity audit |
| `21_generate_manuscript_tables.py` | Manuscript tables |
| `22_publication_network_visualization.py` | Network visualization |

Scripts 09–13 preserve the earlier integration workflow and associated outputs.

## 6. Principal Findings

### Integrated evidence

- DGIdb unique gene–drug pairs: 1,040
- ClinPGx individual-drug evidence records: 281
- Unique ClinPGx gene–drug pairs: 34
- Shared DGIdb–ClinPGx pairs: 24
- Total integrated gene–drug pairs: 1,050

### Network characteristics

| Characteristic | Comprehensive | Conservative |
|---|---:|---:|
| Nodes | 896 | 890 |
| Gene nodes | 4 | 4 |
| Drug nodes | 892 | 886 |
| Edges | 1,050 | 1,040 |
| Connected components | 1 | 1 |

Both networks are bipartite and contain no isolated nodes.

The conservative network excludes ten ClinPGx-only regimen-derived associations without DGIdb support or single-drug ClinPGx support.

The final internal data integrity audit passed all 16 checks. These checks establish computational consistency, not independent biological validation.

## 7. Figures and Tables

Publication figures are stored in `results/figures/`.

The principal quantitative figures include:

- Gene-wise drug association counts.
- Comprehensive and conservative Jaccard similarity heatmaps.
- Shared drug-label comparisons.
- Normalized bipartite connectivity.

An additional network visualization is provided as a supplementary overview.

Research tables and GraphML network files are stored in `results/tables/`.

## 8. Repository Structure

```text
Human_Cancer_Gene_Drug_Project/
├── data/
│   ├── raw/
│   └── processed/
├── results/
│   ├── figures/
│   └── tables/
├── scripts/
├── cancer_bioinfo_environment.yml
├── requirements.txt
├── .gitignore
└── README.md

