# Data dictionary (included processed source tables)

All tables are CSV unless noted; values are from the original analysis. Large raw/processed matrices are not included — see `../docs/DATA_AVAILABILITY.md`.

## `fmost/`

Corrected fMOST source-group × projection-class × target-area prior (from workbook sheets 5/6/7):

- `source_group_class_target_prior_long.csv` — 144 rows: `source_group`, `class_coarse` (SCPN/CPN_like/CThPN), `target_area` (CP, AId, ACB-I, RSP-I, BLA-I, ECT-I, LHA-I, VTA-I), `fMOST_n`, `weight_of_10target_count`, `rank`, `spider_targets_equivalent`.
- `source_group_class_target_prior_top.csv` — 18 rows: top1/top3 target per source_group × class.

## `discovery/`

Outputs of the developmental discovery pipeline (Figure 1H–N):

- `A_deg_class_age_stats.csv` — Stream A class effects / age effects / interactions for all genes.
- `B_sharegene_gene_summary.csv`, `B_sharegene_membership.csv`, `B_sharegene_cross_class_core.csv` — Stream B Sharegene.
- `C_wgcna_module_traits.csv`, `C_wgcna_module_summary.csv`, `C_wgcna_hubgenes.csv` — Stream C WGCNA module–age correlations and hubs.
- `D_temporal_gene_modules.csv`, `D_temporal_module_top_genes.csv` — Stream D temporal modules.
- `E_address_gated_candidates.csv`, `E_top100_address_candidates.csv`, `E_evidence_matrix_all_genes.csv`, `E_provisional20_*` — integrated address-focused candidates.
- `F_validation_summary.csv`, `F_validation_paired_long.csv`, `F_validated_strong_candidates.csv`, `F_provisional20_validation.csv` — donor/sample-level validation.
- `G_enrichr_strong.csv`, `G_enrichr_provisional20.csv`, `G_enrichr_all.csv` — Enrichr enrichment.
- `H_final20_candidate_panel.csv` — compact provisional candidate panel.

## `pseudobulk/`

- `pseudobulk_logexpr_projection_mean.csv.gz` — local 46-group (non-Other) single-cell pseudobulk mean log-normalized expression; used for Figure 2 integrated gene-page single-cell trajectories.
- `pseudobulk_group_summary_projection.csv` — group metadata: dataset, age_group, class_projection, n_cells, n_samples, target prior fields (updated from corrected fMOST top table).
- `wgcna_pbresid_*`, `wgcna_sample_info.csv` — local WGCNA-aligned residualized matrices/summary; server WGCNA outputs are in `discovery/`.

## `sfari/`

- `SFARI_GO_AXON_25_genes.csv` — 25 Dev∩SFARI∩GO_AXON genes with SFARI score, co-disease flags, GO_AXON/AxonOrAdhesion, developmental class/rank/validation.
- `SFARI_overlap_73_genes.csv` — 73 Dev∩SFARI genes with annotations.
- `SFARI_disease_overlap_summary.csv` — six-disease counts for SFARI and the 73-gene subset.
- `SFARI_73_disease_patterns.csv`, `SFARI_intersection_summary.csv` — exact co-disease patterns and gene-set counts.

## `stereo/`

- `stereo_all6_cortex_mean.csv` — 25 genes × six stages cortical mean log expression.
- `stereo_all6_noncortex_mean.csv` — non-cortical mean.
- `stereo_all6_cortical_spot_counts.csv` — cortical definition and spot counts per stage.

## `umap/`

- `celltype_S1class_unified_crosswalk.csv` — native label → S1_class mapping.
- `celltype_S1class_unified_counts_by_dataset.csv` — counts per dataset × S1_class.

## `integrated/`

- `integrated_25gene_annotations.csv` — per-gene class, SFARI score, co-disease flags, GO_AXON, AxonOrAdhesion, developmental rank/validation.
- `SFARI_GO_AXON_25_genes.csv` — copy of SFARI 25-gene table.

See `../docs/KNOWN_ISSUES_AND_FIXES.md` before using the fMOST target-prior columns or Figure 1I counts.
