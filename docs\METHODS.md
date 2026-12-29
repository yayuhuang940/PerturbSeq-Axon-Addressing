# Methods, statistics and caveats

This document describes the analysis behind Figures 1–2. It is a compact methods reference for the code in this repository; update formatting/authorship details for the manuscript.

## 1. Data sources

| Data | Use | Notes |
|---|---|---|
| fMOST whole-brain projection counts (10-target workbook) | Figure 1A–D target composition; target prior | Workbook `10靶点×源皮层×细胞类群×发育类群_矩阵_SCPN.xlsx`; sheets 5a_SCPN/PT, 5b_CPN/IT, 5c_CThPN/CT. CP-I/CP-C and AId-I/AId-C are merged because fMOST has no side labels. |
| SPIDER-seq / adult projection metadata | Figure 1A context; earlier 10-target/20-gene prior analyses | SPIDER-seq processed metadata and correlation tables are not fully stored in this repo. fMOST target prior was **not** used for discovery ranking. |
| PFC developmental scRNA-seq (PFC_lab_v2) | Single-cell UMAP E; pseudobulk discovery; validation | 186,219 cells; 17 S1_class classes; 5 age groups. PFC `sample` is period-level, not donor-level. |
| S1 2021 developmental scRNA-seq (SSp) | Single-cell UMAP F; pseudobulk discovery; validation | 81,435 cells; 15 S1_class classes; ages E10.5–P4. |
| VIS 2025 developmental atlas | Single-cell UMAP G; pseudobulk discovery; validation | 562,608 age-assigned cells; 7 age groups; native `class_label`/`subclass_label` mapped to S1_class. |
| Developmental Stereo-seq (E12.5, E14.5, E16.5, P1, P7, P14) | Figure 2C–N integrated validation | Processed h5ad objects; `X` is already log-normalized; raw-count layers present for E12.5/E14.5/E16.5/P7, absent for P1/P14. |
| SFARI mouse full annotation table with GO_AXON + GeneCards co-disease flags | Figure 2A–B; 25-gene annotation | 1,230 SFARI genes; 6 co-disease flags (Epilepsy, ID, ACC, Autism, Cerebral Palsy, NCARS); GO_AXON 257. |
| Enrichr (GO BP / KEGG / Reactome) | Figure 1M | Enrichr API queries on 267 validated-strong candidates; GO_Biological_Process_2023. |

## 2. Developmental pseudobulk and discovery (Figure 1H–N)

### 2.1 Pseudobulk groups

- Unit: `dataset × age_group × projection_class`; classes CPN_like, SCPN, CThPN; Other excluded.
- 43 groups used for discovery (15 CPN_like, 13 SCPN, 15 CThPN; SSp 11, PFC 14, VIS 18); 18,827 genes.
- Mean log-normalized expression per group. These are group-level summaries, not single-cell DE.
- Age groups: E10.5–E15.5, E16–E18.5, P0–P2, P3–P7, P8–P12, P13–P28, Adult (Adult always last). PFC starts E16–E18.5; SSp ends P3–P7.

### 2.2 Stream A — class differential programs

- One-vs-rest OLS per class: `expression ~ is_c + age_index + dataset`; coefficient = class effect; BH FDR across genes.
- Per-dataset class effect: within dataset `expression ~ is_c + age_index`; used for sign consistency (`n_ds_same_sign`).
- Age effect: `expression ~ age_index + class + dataset`; partial R² of age.
- Age × class divergence: `expression ~ is_c * age_index + dataset`; interaction coefficient and BH FDR.

### 2.3 Stream B — Sharegene

- For each dataset × class, top 200 genes with positive class effect (`~ is_c + age_index`) define the class-enriched program.
- `share_n_ds_max`: number of datasets (SSp/PFC/VIS) containing the gene in top 200 for its best class; core = ≥2 datasets.
- `share_n_classes_core`: number of projection classes in which the gene is a core gene.
- Cross-class-shared genes are treated as permissive programs, not necessarily class-private address genes.

### 2.4 Stream C — WGCNA modules

- WGCNA on 43 class × age pseudobulk groups; class and dataset means residualized per gene; top 8,000 variable genes; signed network; `minModuleSize=20`, `mergeCutHeight=0.25`.
- 4 non-grey modules: M1 n=3324 (age r=+0.79), M2 n=2395 (r=−0.56), M3 n=1268 (r=+0.19), M4 n=488 (r=−0.23).
- Module eigengene = mean z-score of module genes; kME = correlation of gene with eigengene; hub rank = kME.
- M1 is a late/mature program and is de-emphasized in the address-focused score.

### 2.5 Stream D — temporal modules

- Residualize expression by class + dataset; per-gene mean residual across 7 age groups; standardize.
- Top 3,000 age-variable genes; KMeans k=5; modules ordered by peak age (T1_early … T5_late).
- Projection-class program scores across age show divergence timing (Figure 1K).

### 2.6 Address-focused integration and validation

Address-focused score weights:
- rank_DEG 0.35 (cross-dataset class effect)
- rank_Age_x_class 0.25 (class-divergent trajectory)
- rank_Sharegene 0.20 (≥2-dataset class enrichment)
- rank_Hub_early 0.20 (M2/M3/M4 early/mid hubs only; M1 late hubs excluded)

Gating: best_class_fdr < 0.1; same sign in ≥2 datasets; Sharegene core in ≥2 datasets. 279 gated candidates; 267 validated strong.

Sample/donor-level validation:
- VIS donor-level pseudobulk (48 donors, 140 groups; 45 donor pairs/class contrast); S1/SSp sample-level (13 samples; 9–10 pairs); PFC sample-level (6 samples; 4–6 pairs).
- Paired t-test of class c minus mean(other classes) across samples/donors; BH FDR; strong definition: VIS FDR<0.1 and same sign in all three datasets (VIS, S1, PFC). 267/279 strong.
- P-values are exploratory group-level ranking for discovery; donor-level validation supports class-direction but is not target-specific functional evidence.

### 2.7 Functional enrichment

- Enrichr API on 267 validated-strong candidates (mouse symbols uppercased; Gm* excluded); GO BP / MF / CC, KEGG 2021 Human, Reactome 2022.
- Figure 1M uses GO_Biological_Process_2023, top terms by adjusted P; bar = log10 adjusted P(Enrichr).

### 2.8 Visualization scripts

- `figure1/scripts/04_discovery_publication_ABC.py`: Fig08a (H), Fig09a (I), Fig09b (L), Fig10c (K), plus other Fig08–10 panels.
- `figure1/scripts/05_discovery_publication_CHIJ.py`: Fig11a (J), Fig12c (N), Fig14 (M), plus other Fig11–14 panels.
- Final multi-panel crops/letters/annotations were finished in Illustrator.

## 3. fMOST target composition (Figure 1B–D)

- Source: 10-target workbook; 43 source areas grouped into six source groups (Frontal_ORB_Insula, SSp_SSs, VIS, AUD, MOp, Assoc_Limbic).
- Target areas: ACB-I, BLA-I, ECT-I, RSP-I, VTA-I, LHA-I, CP (CP-I/CP-C merged), AId (AId-I/AId-C merged).
- Correct sheet mapping: sheet **5** = 5a_SCPN/PT; sheet **6** = 5b_CPN/IT; sheet **7** = 5c_CThPN/CT. An earlier script used 6/7/8 (off by one); this repo uses the corrected mapping.
- `01_make_fmost_target_prior.py` outputs long and top tables; `02_plot_fmost_target_composition.py` reproduces B–D. B percentages are per target across the three classes. C/D dot area ∝ fMOST_n.
- The final TIFF includes additional fine source groups not represented in the local six-group table; final layout/annotation was edited in Illustrator.
- fMOST prior was **not used in ranking** of developmental candidate genes; it is an independent prior/annotation.

## 4. Single-cell UMAPs (Figure 1E–G)

- PFC/SSp: native `S1_class`; VIS: mapped to S1_class: IT Glut→CPN; nonIT Glut split by subclass (L6 CT/L6b→CThPN, L5 ET→SCPN, L5 NP→NearProjecting); GABAergic→Inhibitory; CR Glut→CR; IMN→Migrating_neurons; RG/Glioblast/NEC→NSC; Astro-Epen→Astro; OPC-Oligo→Oligo; Immune→Microglia; Vascular Endo NN→Endo; VLMC/Peri/SMC/ABC→VLMC.
- UMAP axes are for visualization; no statistical test. Large UMAP plot tables not stored in repo; script `03_umap_s1_unified.py` requires server inputs.

## 5. SFARI / co-disease intersection (Figure 2A–B)

- Developmental candidates: 279 gated (`E_address_gated_candidates.csv`).
- SFARI table: 1,230 genes, gene score, six disease flags, `GO_AXON`, `AxonOrAdhesion`.
- Case-insensitive symbol matching; no formal ortholog translation; 73 Dev∩SFARI; 25 Dev∩SFARI∩GO_AXON.
- Co-disease flags from GeneCards search lists; not clinically curated gold standard. Disease sets highly overlapping (ID 1,135; Autism 1,124; ID∩Autism 1,088).
- Figure 2A is the three-set Venn (279/1,230/257); B shows exact patterns among the 73 Dev∩SFARI genes (UpSet-style; 6-way Venn unreadable).
- `01_sfari_intersection_venn_upset.py` produces A/B and tables; final A/B layout edited in Illustrator.

## 6. Integrated gene pages (Figure 2C–N)

- Gene set: 25 Dev∩SFARI∩GO_AXON genes (known wiring/SFARI core; not novel candidates).
- Header: developmental class, SFARI score, number of co-diseases (of 6), GO_AXON.
- A: single-cell pseudobulk region × age (PFC/SSp/VIS) within the gene's best class; 43 groups? 46 non-Other groups used in the local pseudobulk matrix (PFC 14, SSp 12, VIS 20; includes only CPN_like/SCPN/CThPN).
- B: Stereo-seq cortex vs non-cortex across six stages; processed `X` is already log-normalized; no re-normalization.
- C: six Stereo-seq maps; cortical spots defined per stage; color = per-gene, per-stage 99th-percentile relative expression among cortical spots.
- Cortical definitions: E12.5/E14.5 `region_14 == Cortex` (491/751); E16.5 `region ∈ {Pall, Pall VZ}` (8,549); P1 `cortex_area == 1` (1,060); P7 cortical layers L1–L6 (12,599); P14 `cortex_area == 1` (6,013). SPall is subpallium (contrast only).
- All pages generated by `02_integrated_gene_pages.py`; final Figure 2 uses CDH2, RELN, DCC, CDH11; dashed guides/zoom boxes added in Illustrator.

## 7. Caveats

1. Discovery FDR/p-values are pseudobulk group-level exploratory; n=43 groups, not 43 independent biological replicates. Donor/sample-level validation supports class-direction, not target specificity.
2. WGCNA n=43 is modest; no bootstrap stability analysis. SCPN is the smallest class.
3. fMOST target prior is class/source-group-level and not target-specific single-cell truth; LHA/VTA prior is PFC-dominant; not causal.
4. SFARI/GO_AXON/co-disease are prior annotations; matching by symbol (not formal ortholog mapping); disease flags from GeneCards are not clinical gold standard.
5. The 25 genes are **known positives**; Figure 2 is positive-control validation, not novel discovery. Some are broad axon guidance/adhesion genes; known function does not prove target-address specificity.
6. Stereo-seq: cross-stage absolute expression is confounded by bin size/section type/processing (P1 bin100, P7 bin50, E16.5 cell-bin, E12.5/E14.5 whole embryo). Early cortical spots are sparse (491/751); P1 high values should not be called a universal biological peak. No statistical tests; spots are not independent biological replicates.
7. All final figure layouts were assembled in Illustrator; code produces components; panel letters/crops/zoom annotations may differ slightly from TIFF.
8. Figure 1I has a label/order discrepancy in the TIFF (VIS only vs SSp+PFC counts); see KNOWN_ISSUES_AND_FIXES.md.
