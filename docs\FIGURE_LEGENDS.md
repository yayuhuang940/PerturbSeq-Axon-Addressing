# Draft manuscript figure legends

These legends describe the panels in the assembled `Perturb-seq Figure1.tif` and `Perturb-seq Figure2.tif` (2026-12-29). They are written for manuscript use; align final panel letters/crops and the Figure 1I label check before submission.

## Figure 1. Analytical framework for discovering axon address mapping genes

**A**, Conceptual schematic of the strategy combining fMOST axonal projection data, SPIDER-seq and developmental multi-cortex single-cell data to link cortical source projection classes (CPN/IT, SCPN/PT, CThPN/CT) to axonal target regions. PFC, prefrontal cortex; SSp, somatosensory cortex; VIS, visual cortex.

**B**, Target-projecting fMOST neurons (%) by cortical source projection class for each axon target region. Rows: target areas (VTA-I, LHA-I, CP-I/CP-C, ACB-I, RSP-I, BLA-I, AId-I/AId-C, ECT-I). Colors: CPN (IT) blue, SCPN (PT) orange, CThPN (CT) purple. Percentages are computed across the three source classes per target from fMOST counts.

**C, D**, Dot matrices of fMOST target-projecting neuron counts by cortical source group for **C** CPN (IT) and **D** SCPN (PT). Rows: target regions; columns: cortical source groups. Dot area is proportional to fMOST neuron count; numbers are printed. CP-I/CP-C and AId-I/AId-C are merged because fMOST lacks hemisphere-side labels.

**E–G**, UMAPs of the developmental multi-cortex single-cell datasets: **E**, PFC (n = 186,219); **F**, SSp (n = 81,435); **G**, VIS (n = 562,608 age-assigned cells). Cell types are the harmonized developmental S1_class nomenclature (PFC/SSp native S1_class; VIS native labels mapped to S1_class). Axis: UMAP1/UMAP2. VIS IT Glut → CPN; nonIT Glut split by subclass (L6 CT/L6b → CThPN, L5 ET → SCPN, L5 NP → NearProjecting); GABAergic classes → Inhibitory; etc.

**H**, Volcano plot of the CPN_like projecting class effect (one-vs-rest OLS on 43 pseudobulk groups, adjusted for age and dataset) against −log10 FDR. Red: positive class effect (FDR<0.05); blue: negative; gray: not significant. Labels indicate selected top genes (e.g. Lhx2, Ptn, Cux2, Satb2, Cux1, Plxna4). Numbers: 546 positive / 295 negative at FDR<0.05. FDR is group-level exploratory (see Methods).

**I**, Cortex sharegene overlap: number of CPN_like top-200 class-enriched genes shared across datasets: SSp only 139; PFC only 82; VIS only 23?; SSp+PFC 98?; SSp+VIS 7; PFC+VIS 64; All 3 31. **Label/order check:** the CPN_like membership table gives VIS only = 98 and SSp+PFC = 23 for patterns 1 and 110; the TIFF appears to show the reverse. Confirm before submission. Gray = 1 dataset, light blue = 2 datasets, dark blue = 3 datasets.

**J**, WGCNA module eigengene vs developmental age index (0–6) after class and dataset residualization (n = 43 pseudobulk groups). Four modules: M1 (n = 3,324, r = +0.79*), M2 (n = 2,395, r = −0.56*), M3 (n = 1,268, r = +0.19), M4 (n = 488, r = −0.23). Color = Pearson r; * p < 0.05 (Pearson, not FDR). M1 late/mature; M2 early; M3/M4 weak/early-mid.

**K**, Projection-class program divergence across age: mean class-program score (z) for CPN_like, SCPN and CThPN across age groups. Shows timing of divergence of the three class programs.

**L**, Top 15 cross-dataset shared class genes per class (present in ≥2 datasets; row z-score). Columns: 43 pseudobulk groups ordered projection class → dataset → age; rows: selected core genes; color = row z-score. Cross-dataset shared genes are permissive programs and are not used alone as class-private address genes.

**M**, GO Biological Process enrichment of the 267 validated-strong candidates (Enrichr, GO_Biological_Process_2023). Bar length = log10 adjusted P (Enrichr); top 18 terms are shown (e.g. modulation of chemical synaptic transmission, ephrin receptor signaling, nervous system development, neuron projection development, regulation of cell-matrix adhesion, axonogenesis, axon guidance, cell-cell adhesion). n = 267 input genes.

**N**, Developmental trajectories of provisional class-balanced 20 address-focused genes; final panel highlights Tcf4 [CPN_like] and Robo1 [SCPN]. x = age; y = developmental trajectory (mean class-program/expression signal); colors: projection class. The complete 20-gene grid is produced by `figure1/scripts/05_discovery_publication_CHIJ.py` (Fig12c); final N is a two-panel selection/annotation.

## Figure 2. Screening with other datasets

**A**, Three-set Venn: developmental gated candidates (279) ∩ SFARI genes (1,230) ∩ SFARI GO_AXON genes (257). Counts: developmental-only 206; developmental∩SFARI not GO_AXON 48; all three 25; SFARI-only (not GO_AXON) 925; SFARI∩GO_AXON not developmental 232; GO_AXON-only 0. Symbol matching was case-insensitive (no formal ortholog translation).

**B**, Exact co-disease patterns among the 73 Dev∩SFARI genes (UpSet-style). Top bar = number of genes per pattern; bottom dot matrix = membership in NCARS, CP, ASD, ACC, ID, Epi. Largest pattern: 31 genes in Epilepsy+ID+ACC+Autism+Cerebral palsy (not NCARS); 3 genes in all six diseases.

**C–E, CDH2** (CThPN; SFARI score 3; 6/6 co-diseases; GO_AXON=1). **C**, Single-cell pseudobulk mean log-normalized expression across developmental age in PFC (blue), SSp (green) and VIS (orange) within the best projection class CThPN. **D**, Stereo-seq cortical vs non-cortical mean log-normalized expression across all six stages (E12.5, E14.5, E16.5, P1, P7, P14); red solid = cortex; gray dashed = non-cortex. **E**, Stereo-seq spatial expression across the six stages; colored spots = cortical spots used for quantification; gray = other brain regions; color = within-stage relative expression per gene (99th percentile of cortical spots). Dashed guide/zoom boxes in the assembled panel were added in Illustrator.

**F–H, RELN** (SCPN; SFARI score 1; 5/6 co-diseases; GO_AXON=1). Panels as in C–E; F, single-cell region × age; G, Stereo cortex vs non-cortex; H, spatial maps.

**I–K, DCC** (CPN_like; SFARI score 2; 5/6 co-diseases; GO_AXON=1). Panels as in C–E; K highlights the P7 cortical layer pattern with a dashed zoom box.

**L–N, CDH11** (CThPN; SFARI score 2; 6/6 co-diseases; GO_AXON=1). Panels as in C–E; N highlights the P7 pattern with a dashed zoom box.

## Caveats for legends/methods

- These 25 genes are the **known wiring / SFARI / GO_AXON core**; Figure 2 is descriptive validation / positive-control evidence, **not novel-candidate discovery** and not causal proof.
- SFARI co-disease flags come from GeneCards co-disease searches, not curated clinical gold-standard sets; ID and Autism are highly overlapping.
- Figure 1B–D fMOST target composition was regenerated from the corrected workbook sheet mapping; see `KNOWN_ISSUES_AND_FIXES.md`.
- Stereo-seq processed `X` is already log-normalized; P1 bin100 / P7 bin50 / E16.5 cell-bin and whole-embryo E12.5/E14.5 make cross-stage absolute levels non-comparable; early cortex spots 491/751 are sparse. Avoid calling P1 a universal biological peak.
- Figure 1H–L discovery statistics are pseudobulk group-level exploratory (n=43 groups, not 43 independent donors); donor/sample-level validation is reported in the methods and downstream tables.
- Figure 1I label check and any final Illustrator edits should be resolved before journal submission.
