# Computational Reproducibility Report

## Project
**Human Cancer Gene–Drug Interaction and Pharmacogenomic Network Analysis**

**Repository:** https://github.com/Adibioinfo/Human_Cancer_Gene_Drug_Project  
**Version:** 1.0.0  
**Zenodo DOI:** https://doi.org/10.5281/zenodo.24852074  
**Audit date:** 5 December 2026

## 1. Purpose

This audit evaluated whether selected downstream computational stages of the project could be executed successfully using the committed repository, available data files, and the specified computational environment.

Testing was performed in an isolated Git worktree to protect the original project files.

## 2. Computational environment

- Operating environment: Ubuntu (WSL)
- Python: 3.11 series
- Conda environment: cancer_bioinfo
- Dependency specification: cancer_bioinfo_environment.yml
- Repository revision tested: 93fe985

## 3. Scripts tested

| Script | Function | Result |
|---|---|---|
| 09b_corrected_evidence_integration.py | Integrates DGIdb and ClinPGx evidence | PASS |
| 15_build_comprehensive_conservative_networks.py | Constructs comprehensive and conservative networks | PASS |
| 20_final_data_integrity_audit.py | Performs final data integrity checks | PASS |
| 17_network_topology_analysis.py | Calculates network topology and overlap statistics | PASS |
| 18_bipartite_centrality.py | Calculates normalized bipartite connectivity | PASS |
| 19_publication_figures.py | Generates publication figures | PASS |
| 22_publication_network_visualization.py | Generates integrated network visualization | PASS |
| 21_generate_manuscript_tables.py | Generates manuscript tables | PASS |

## 4. Evidence integration results

The integration workflow reproduced the following results:

- DGIdb unique gene–drug pairs: 1,040
- ClinPGx individual-drug evidence records: 281
- ClinPGx unique gene–drug pairs: 34
- Shared DGIdb–ClinPGx pairs: 24
- Comprehensive integrated pairs: 1,050
- Conservative integrated pairs: 1,040

The integration arithmetic was consistent:

1,040 + 34 - 24 = 1,050

## 5. Network construction results

| Characteristic | Comprehensive | Conservative |
|---|---:|---:|
| Gene nodes | 4 | 4 |
| Drug nodes | 892 | 886 |
| Total nodes | 896 | 890 |
| Edges | 1,050 | 1,040 |
| Connected components | 1 | 1 |
| Bipartite structure | Yes | Yes |
| Self-loops | 0 | 0 |

Both network construction workflows completed successfully.

## 6. Data integrity audit

The final data integrity audit reported:

- Checks passed: 16
- Checks failed: 0
- Overall result: ALL CHECKS PASSED

No missing Gene_Symbol or Drug_Normalized values were reported in the audited integrated data.

## 7. Network analysis and visualization

The network topology and bipartite centrality scripts executed successfully and reproduced the project’s gene-level association and connectivity statistics.

The publication figure generation scripts also completed successfully, producing network visualizations and supporting publication figures in PNG and PDF formats.

## 8. Manuscript table reproducibility

The manuscript table generation script successfully regenerated five tables:

1. Gene-wise evidence
2. Evidence provenance
3. Network characteristics
4. Pairwise drug overlap
5. ClinPGx evidence status

Each regenerated CSV file was compared against its committed Git version using `git diff`.

All five files were reported as IDENTICAL.

## 9. Scope and limitations

This report documents successful execution of the selected downstream integration, network analysis, integrity checking, visualization, and manuscript table generation stages.

It does not establish that every script in the repository has been independently rerun. In particular, upstream data retrieval workflows and live external database/API responses were not comprehensively revalidated as part of this audit.

The results demonstrate computational consistency with the committed project data and outputs under the tested environment. They do not constitute independent biological validation, clinical validation, or confirmation that every database association represents a direct experimentally validated interaction.

## 10. Conclusion

The selected downstream computational workflows executed successfully in an isolated test worktree. The final data integrity audit passed all 16 checks, and all five regenerated manuscript tables were identical to their committed versions.

The audit therefore supports reproducibility of the tested computational stages using the repository’s committed data and specified environment.

---

**Report prepared for the project repository and supplementary research documentation.**
