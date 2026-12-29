# Data availability

This repository is **code + processed panel source tables + documentation**. It does not contain the large raw/processed single-cell, Stereo-seq or fMOST matrices. Before publishing, add the repository DOI / data DOI / accession numbers below.

## Included in this GitHub repo

| Folder | Contents | Notes |
|---|---|---|
| `data/fmost/` | Corrected fMOST target-prior long/top tables | Derived from the 10-target workbook; reproducible via `figure1/scripts/01_make_fmost_target_prior.py` |
| `data/discovery/` | Discovery result tables (`A_*`, `B_*`, `C_*`, `D_*`, `E_*`, `F_*`, `G_*`, `H_*`) | ~30 MB; directly used for Figure 1H–N; includes `E_evidence_matrix_all_genes.csv` and `A_deg_class_age_stats.csv` |
| `data/pseudobulk/` | Local 46-group pseudobulk mean matrix (`.csv.gz`, 4.8 MB), group metadata, WGCNA residualized matrices | Used for Figure 2A/2B-like panels and integrated gene pages (single-cell region×age); WGCNA input files also listed |
| `data/sfari/` | SFARI 25-gene annotation, 73-gene overlap, co-disease patterns and summary | Derived from the SFARI master table; Figure 2A–B |
| `data/stereo/` | All-stage cortical/non-cortical mean tables and cortical spot count definitions | Used for integrated gene pages; extracted 25-gene NPZ matrices are not stored here |
| `data/umap/` | S1_class crosswalk and counts by dataset | UMAP tables are not stored here |
| `data/integrated/` | 25-gene integrated annotation table | Figure 2 gene-page headers |

## Not included in GitHub (large / restricted)

| Data | Location / source | Access |
|---|---|---|
| PFC developmental scRNA-seq | `02_PFC_lab_v2/` (Seurat RDS / h5ad, 186,219 cells) | Obtain from the original data provider / add accession |
| S1 2021 developmental scRNA-seq | `01_S1_2021/S1_2021_annotated.h5ad` (81,435 cells; 10.7 GB) | Public original dataset / add accession |
| VIS 2025 developmental atlas | `07_three_cortex/results/VIS_metadata_UMAP_full.h5ad`; raw `/home/fanxiaoyu/DevVIS_scRNA/DevVIS_scRNA_processed.h5ad` (40.7 GB) | Public original dataset / add accession |
| Stereo-seq processed objects (E12.5, E14.5, E16.5, P1, P7, P14) | `F:\2.实验结果\1.Perturb Gene Screening\Development Mouse Brain stereo-seq\h5ad Data\processed\*_processed.h5ad` | Original data provider / add accession |
| Extracted 25-gene Stereo matrices and full UMAP plot tables | `Figure2_validation_local\stereo_*_25genes.npz`; server `08_address_discovery/data/UMAP_plot_*.csv` | Regenerate with scripts; or request from authors |
| fMOST 10-target workbook | `F:\2.实验结果\1.Perturb Gene Screening\Develop 3 cortex\10靶点×源皮层×细胞类群×发育类群_矩阵_SCPN.xlsx` | Original fMOST data provider |
| SFARI master annotation table + GeneCards co-disease lists | `SFARI_mouse_full_annotations_with_GO_AXON(1).csv`; `1.20250725 Co-Disease list/` | Public SFARI / GeneCards-derived; add source citation |
| WGCNA R intermediate objects / full single-cell matrices | original server project `08_address_discovery/data/` | Request / add accession |

## Before making the repo public

1. Fill the accession numbers / DOIs / data provider names in this file.
2. Confirm consent/licence for all human or animal-derived datasets and fMOST/SPIDER-seq data.
3. If required by the journal, deposit large matrices on Zenodo/OSF/GEO and link them here.
4. Do not upload raw personal paths or unpublished collaborator data without permission.

## Reproducibility from included data

- `figure1/scripts/01_make_fmost_target_prior.py` + `02_plot_fmost_target_composition.py` run from the included workbook path (workbook external) and included source tables.
- `figure1/scripts/04_discovery_publication_ABC.py` and `05_discovery_publication_CHIJ.py` require `discovery_matrix_logexpr.csv.gz` and WGCNA/WGCNA-like intermediate matrices on the original server; their result tables are in `data/discovery/`.
- `figure2/scripts/02_integrated_gene_pages.py` requires edited local paths to `data/pseudobulk/`, `data/stereo/`, extracted Stereo NPZ, and the SFARI 25-gene table; large matrices are external.
