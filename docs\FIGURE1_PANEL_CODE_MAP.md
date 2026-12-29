# Figure 1 — panel-to-code map

Figure 1: **"Analytical framework for discovering axon address mapping genes"**.  
The final multi-panel layout was assembled in Adobe Illustrator. The table below maps each panel to the data-driven code and source tables; final fonts, panel letters, dashed guides and some selected-panel crops were applied in Illustrator.

## Panel map

| Panel | Figure content | Code / entry point | Inputs | Outputs / notes |
|---|---|---|---|---|
| **A** | Conceptual schematic: fMOST + SPIDER-seq strategy, PFC/SSp/VIS source→target projections | **Not programmatic** — illustrated in Illustrator | — | Source artwork `Perturb-seq Figure1.ai` (not in repo); no data code |
| **B** | Target-projecting fMOST neurons (%) by source projection class, per target region | `figure1/scripts/02_plot_fmost_target_composition.py` (B section); upstream table from `01_make_fmost_target_prior.py` | `data/fmost/source_group_class_target_prior_long.csv` | `figure1/figures_reproduced/Figure1B_fmost_target_class_composition.{pdf,png}`. Verified numbers match the TIFF: VTA-I 99% SCPN; LHA-I 84% SCPN + 13% CThPN; CP-I/CP-C 58% CPN + 25% SCPN + 17% CThPN; etc. |
| **C** | fMOST target-projecting neuron counts: CPN (IT), target × source group dot matrix | `figure1/scripts/02_plot_fmost_target_composition.py` (C/D section) | same long table (corrected `CPN_like` sheet 5b) | `figure1/figures_reproduced/Figure1CD_fmost_target_source_dotmatrix.{pdf,png}`. The local grouped table has six source groups; the TIFF additionally shows finer source groups. Dot area ∝ fMOST_n; numbers printed. |
| **D** | fMOST target-projecting neuron counts: SCPN (PT), target × source group dot matrix | `figure1/scripts/02_plot_fmost_target_composition.py` (C/D section) | same long table (corrected `SCPN` sheet 5a) | Same file as C; orange panel D |
| **E** | PFC UMAP: developmental cell types (S1_class), n = 186,219 | `figure1/scripts/03_umap_s1_unified.py` (PFC section) | `data/umap/` crosswalk/counts; server `08_address_discovery/data/UMAP_plot_PFC.csv`; PFC UMAP export | Original output: `Fig18a_PFC_UMAP_S1class_unified_celltype.{png,pdf}` and combined `Fig18_*_celltype_age`; final E–G use the cell-type UMAPs |
| **F** | SSp UMAP: developmental cell types (S1_class), n = 81,435 | `figure1/scripts/03_umap_s1_unified.py` (SSp section) | `data/umap/`; server `UMAP_plot_SSp.csv` | Original output: `Fig19a_SSp_...` / `Fig19_*` |
| **G** | VIS UMAP: developmental cell types (S1_class; VIS native labels harmonized to S1_class), n = 562,608 | `figure1/scripts/03_umap_s1_unified.py` (VIS section) | `data/umap/`; server `07_three_cortex/results/VIS_metadata_UMAP_full.h5ad` (`global_umap`) | Original output: `Fig20a_VIS_...` / `Fig20_*`; VIS IT→CPN, nonIT→CThPN/SCPN/NearProjecting, etc. |
| **H** | Projecting DEG volcano: CPN_like class effect vs −log10 FDR; 546 positive / 295 negative | `figure1/scripts/04_discovery_publication_ABC.py` — section `Fig08a` | `data/discovery/A_deg_class_age_stats.csv`; `data/pseudobulk/` for group metadata | Original output `Fig08a_DEG_volcano_class.{png,pdf}` (3 class panels; final H shows CPN_like) |
| **I** | Cortex sharegene overlap bar: SSp only 139, PFC only 82, VIS only 23?; SSp+PFC 98?; SSp+VIS 7; PFC+VIS 64; All 3 31 | `figure1/scripts/04_discovery_publication_ABC.py` — section `Fig09a` | `data/discovery/B_sharegene_membership.csv` (CPN_like) | Original output `Fig09a_sharegene_overlap.{png,pdf}` (three class panels). **Label/order discrepancy**: data for CPN_like are `SSp only=139, PFC only=82, VIS only=98, SSp+PFC=23, SSp+VIS=7, PFC+VIS=64, All 3=31`; the TIFF appears to print 23 over VIS only and 98 over SSp+PFC. Confirm/fix before submission. |
| **J** | WGCNA modules vs developmental age (class & dataset residualized): M1 n=3324 r=+0.79*; M2 n=2395 r=−0.56*; M3 n=1268 r=+0.19; M4 n=488 r=−0.23 | `figure1/scripts/05_discovery_publication_CHIJ.py` — section `Fig11a` | WGCNA results: `data/discovery/C_wgcna_module_traits.csv` etc.; WGCNA modules from `02_wgcna_modules.R` | Original output `Fig11a_WGCNA_module_trait_heatmap.{png,pdf}`; `*` = Pearson p<0.05 (not FDR); n=43 pseudobulk groups |
| **K** | Class divergence timing: mean class-program score (z) across age; CPN_like / SCPN / CThPN | `figure1/scripts/04_discovery_publication_ABC.py` — section `Fig10c` | `data/discovery/D_temporal_*`; `data/pseudobulk/` matrix | Original output `Fig10c_class_program_divergence.{png,pdf}` |
| **L** | Top 15 cross-dataset shared class genes per class (≥2 datasets; row z-score) | `figure1/scripts/04_discovery_publication_ABC.py` — section `Fig09b` | `data/discovery/B_sharegene_gene_summary.csv`, `B_sharegene_membership.csv`; `data/pseudobulk/` | Original output `Fig09b_sharegene_core_heatmap.{png,pdf}` |
| **M** | GO Biological Process enrichment: validated candidates (n=267); bar = log10 adjusted P(Enrichr), top terms | `figure1/scripts/05_discovery_publication_CHIJ.py` — section `GO` / `Fig14` | `data/discovery/G_enrichr_strong.csv`; upstream Enrichr query in `figure1/scripts/upstream/08_enrichr_annotation.py` | Original output `Fig14_GO_enrichment_validated_candidates.{png,pdf}`; Enrichr GO_Biological_Process_2023 |
| **N** | Provisional class-balanced 20: developmental trajectories; selected genes Tcf4 [CPN_like] and Robo1 [SCPN] shown in final N | `figure1/scripts/05_discovery_publication_CHIJ.py` — section `Fig12c` | `data/discovery/E_provisional20_address_class_balanced.csv`; `data/pseudobulk/` matrix | Original output `Fig12c_provisional20_trajectories.{png,pdf}` (20 panels); final N is a crop/selection of two panels, annotated in Illustrator |

## E–N upstream pipeline (reproducible order)

```text
figure1/scripts/upstream/
  01_prepare_discovery_matrix.py   # 15_discovery_prep.py: build 43-group discovery matrix; residualize for WGCNA
  02_wgcna_modules.R               # 16_discovery_wgcna.R: WGCNA signed network -> modules
  03_deg_share_temporal.py         # 17_deg_share_temporal.py: streams A (DEG/interaction), B (sharegene), D (temporal)
  04_hub_analysis.py               # 18_hub_analysis.py: module eigengenes, kME hubs
  05_integrate_streams.py          # 19_integrate.py: address-focused & overall rankings; E_* tables
  06_sample_level_validation.py    # 20_sample_level_candidates.py: donor/sample-level pseudobulk for candidates
  07_donor_validation.py           # 21_donor_validation.py: paired validation -> F_* tables
  08_enrichr_annotation.py         # 22_annotation.py: Enrichr GO/KEGG/Reactome -> G_* tables
```

Then the publication re-plots:

```text
figure1/scripts/04_discovery_publication_ABC.py   # H, I, K, L + other Fig08–10 panels
figure1/scripts/05_discovery_publication_CHIJ.py  # J, M, N + other Fig11–14 panels
figure1/scripts/03_umap_s1_unified.py             # E–G
```

The upstream scripts are the original versions and contain absolute server paths (`/home/fanxiaoyu/perturb_address_mapping_2026-12-23/08_address_discovery`). The `data/discovery/` tables in this repo are the outputs of these steps; the intermediate `discovery_matrix_logexpr.csv.gz`, `A_deg_class_age_stats.csv` (included) and WGCNA intermediate matrices are required to rerun the publication scripts from scratch. See [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md).

## Panel-code honesty notes

- **A** is a conceptual illustration, not generated by code.
- **B–D** were re-derived from the corrected fMOST sheet mapping in `01_make_fmost_target_prior.py`; the local six-group counts reproduce the class-composition percentages and dot-matrix patterns. The published TIFF has extra fine source groups (e.g. Olfactory) not present in the local six-group table; final B–D layout was edited in Illustrator.
- **E–G**: the publication script creates the UMAPs from `UMAP_plot_{PFC,SSp,VIS}.csv` + VIS UMAP h5ad; the large UMAP tables are not stored in this GitHub repo.
- **H–N**: code in `04_` and `05_` creates the complete multi-panel publication figures (Fig08–14); the final Figure 1 uses selected panels/crops (e.g. H = CPN_like volcano; N = Tcf4/Robo1 panels). Panel letters/annotations were finalized in Illustrator.
- **I** label check is noted above and in [KNOWN_ISSUES_AND_FIXES.md](KNOWN_ISSUES_AND_FIXES.md).
