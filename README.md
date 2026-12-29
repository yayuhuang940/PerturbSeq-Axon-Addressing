# Perturb-seq axon-address mapping — analysis code for Figures 1–2

GitHub-ready code and documentation for the analysis behind **Figure 1** (analytical framework and developmental discovery) and **Figure 2** (SFARI/co-disease intersection and integrated per-gene validation) of the Perturb-seq axon-address project.

The repository is organized **by figure panel**, with the panel-to-code map, source tables, figure legends, methods, data availability and upload instructions in `docs/`.

> **Status:** This is a curated snapshot of the analysis code and processed source tables used for the two assembled figures. The final multi-panel layouts were assembled and annotated in Adobe Illustrator; the scripts here generate the data-driven panel components. Large raw/processed single-cell, Stereo-seq and fMOST matrices are not stored in GitHub — see [docs/DATA_AVAILABILITY.md](docs/DATA_AVAILABILITY.md).

## Figures

### Figure 1 — Analytical framework for discovering axon-address mapping genes

![Figure 1 preview](docs/assets/Figure1_preview.png)

- **A**: conceptual schematic of fMOST + SPIDER-seq + developmental multi-cortex strategy.
- **B–D**: fMOST target-projecting neuron composition by source projection class / source group.
- **E–G**: developmental cell-type UMAPs for PFC, SSp and VIS (unified S1_class nomenclature).
- **H–L**: developmental discovery streams — class DEG volcano (H), cortex-sharegene overlap (I), WGCNA module–age trait heatmap (J), class-program divergence timing (K), cross-dataset shared class-gene heatmap (L).
- **M–N**: GO Biological Process enrichment of 267 validated candidates (M), provisional-20 developmental trajectories (N; Tcf4 and Robo1 highlighted).

### Figure 2 — Screening with other datasets and spatial validation

![Figure 2 preview](docs/assets/Figure2_preview.png)

- **A**: three-set Venn — developmental candidates (279) ∩ SFARI (1,230) ∩ GO_AXON (257); 25 genes in all three.
- **B**: exact co-disease patterns among the 73 Dev∩SFARI genes.
- **C–N**: integrated per-gene validation pages for four genes — CDH2 (C–E), RELN (F–H), DCC (I–K), CDH11 (L–N). Each gene has single-cell region × age, Stereo-seq cortex vs non-cortex trajectory, and Stereo-seq spatial maps across E12.5–P14.

## Repository layout

```text
.
├─ README.md
├─ docs/
│  ├─ FIGURE1_PANEL_CODE_MAP.md       # Figure 1 panel-by-panel map (A–N; focus E–N)
│  ├─ FIGURE2_PANEL_CODE_MAP.md       # Figure 2 panel-by-panel map (A–N)
│  ├─ FIGURE_LEGENDS.md               # Draft manuscript legends for both figures
│  ├─ METHODS.md                      # Methods / statistical notes / caveats
│  ├─ DATA_AVAILABILITY.md            # Raw & processed data; what is and is not in GitHub
│  ├─ KNOWN_ISSUES_AND_FIXES.md       # Notes incl. fMOST sheet mapping fix and panel-I label check
│  ├─ GITHUB_UPLOAD_GUIDE.md          # How to create/upload the GitHub repo
│  └─ assets/                         # Figure previews for README
├─ figure1/
│  ├─ README.md                       # Figure 1 code map + how to run
│  ├─ scripts/                        # panel B–D, E–G, H–N + upstream pipeline
│  └─ figures_reproduced/             # reproduced fMOST B–D vector panels
├─ figure2/
│  ├─ README.md                       # Figure 2 code map + how to run
│  ├─ scripts/                        # panel A–B, C–N + Stereo supporting code
│  └─ figures_reproduced/             # reproduced A/B + four gene-page PDFs
├─ data/
│  ├─ discovery/                      # discovery result tables (H–N source data)
│  ├─ pseudobulk/                     # local single-cell pseudobulk matrix & group metadata
│  ├─ fmost/                          # corrected fMOST target-prior tables
│  ├─ sfari/                          # SFARI/GO_AXON/co-disease intersection tables
│  ├─ stereo/                         # Stereo-seq all-stage compartment means & spot counts
│  ├─ umap/                           # cell-type crosswalk & counts
│  ├─ integrated/                     # 25-gene integrated annotation
│  └─ README.md                       # data dictionary
├─ requirements.txt
├─ environment.yml
├─ .gitignore
└─ CITATION.cff
```

## Panel-to-code quick map

### Figure 1

| Panel | Content | Code | Primary data |
|---|---|---|---|
| A | Schematic | not programmatic (Illustrator) | — |
| B–D | fMOST target composition | `figure1/scripts/02_plot_fmost_target_composition.py` | `figure1/scripts/01_make_fmost_target_prior.py` → `data/fmost/` |
| E–G | PFC/SSp/VIS developmental UMAP (S1_class) | `figure1/scripts/03_umap_s1_unified.py` | `UMAP_plot_{PFC,SSp,VIS}.csv`; VIS UMAP h5ad (server) |
| H | CPN_like projecting DEG volcano | `figure1/scripts/04_discovery_publication_ABC.py` (Fig08a) | `data/discovery/A_deg_class_age_stats.csv` |
| I | Cortex-sharegene overlap bar | `figure1/scripts/04_discovery_publication_ABC.py` (Fig09a) | `data/discovery/B_sharegene_membership.csv` |
| J | WGCNA module–age trait heatmap | `figure1/scripts/05_discovery_publication_CHIJ.py` (Fig11a) | `data/discovery/` + WGCNA results |
| K | Class divergence timing | `figure1/scripts/04_discovery_publication_ABC.py` (Fig10c) | `data/discovery/D_temporal_*` |
| L | Cross-dataset shared class-gene heatmap | `figure1/scripts/04_discovery_publication_ABC.py` (Fig09b) | `data/discovery/B_sharegene_*` |
| M | GO BP enrichment (n=267) | `figure1/scripts/05_discovery_publication_CHIJ.py` (Fig14) | `data/discovery/G_enrichr_strong.csv` |
| N | Provisional-20 trajectories | `figure1/scripts/05_discovery_publication_CHIJ.py` (Fig12c) | `data/discovery/E_*` + pseudobulk |

### Figure 2

| Panel | Content | Code | Primary data |
|---|---|---|---|
| A | Venn 279 ∩ SFARI ∩ GO_AXON | `figure2/scripts/01_sfari_intersection_venn_upset.py` | `data/sfari/` |
| B | UpSet of 73 Dev∩SFARI disease patterns | `figure2/scripts/01_sfari_intersection_venn_upset.py` | `data/sfari/` |
| C–E | CDH2 integrated validation | `figure2/scripts/02_integrated_gene_pages.py` (page 12) | `data/pseudobulk/`, `data/stereo/`, extracted Stereo NPZ |
| F–H | RELN integrated validation | `figure2/scripts/02_integrated_gene_pages.py` (page 20) | same |
| I–K | DCC integrated validation | `figure2/scripts/02_integrated_gene_pages.py` (page 06) | same |
| L–N | CDH11 integrated validation | `figure2/scripts/02_integrated_gene_pages.py` (page 16) | same |

Detailed maps, including exact function/section names and outputs, are in:
- [docs/FIGURE1_PANEL_CODE_MAP.md](docs/FIGURE1_PANEL_CODE_MAP.md)
- [docs/FIGURE2_PANEL_CODE_MAP.md](docs/FIGURE2_PANEL_CODE_MAP.md)

## Quick start

```bash
# Python 3.10 recommended
python -m venv .venv
# Windows: .venv\Scripts\activate
source .venv/bin/activate
pip install -r requirements.txt
# R scripts (WGCNA / SeuratObject) require R >= 4.4 and WGCNA
```

Most scripts are the original analysis scripts; they contain absolute input paths from the analysis environment (e.g. `/home/fanxiaoyu/...` or `F:\2.实验结果\...`). Before running, update the `BASE`, `DATA`, `RES`, `FIG` / `OUT` variables at the top of each script (and the workbook path in `figure1/scripts/01_make_fmost_target_prior.py`).

### Verified reproductions in this repo

These were re-run locally from the included source tables:

```bash
python figure1/scripts/01_make_fmost_target_prior.py
python figure1/scripts/02_plot_fmost_target_composition.py
```

- `01_make_fmost_target_prior.py` rebuilds the corrected fMOST target-prior tables (`data/fmost/`).
- `02_plot_fmost_target_composition.py` reproduces Figure 1B–D (`figure1/figures_reproduced/`).

The remaining scripts are archived original versions and require the larger single-cell / Stereo-seq / WGCNA intermediate matrices listed in [docs/DATA_AVAILABILITY.md](docs/DATA_AVAILABILITY.md); see the panel map for the exact inputs.

## Important notes

- **Corrected fMOST sheet mapping:** an earlier local `make_source_target_prior.py` used workbook sheets 6/7/8, shifting `CPN_like`/`SCPN`/`CThPN` labels by one. The corrected script `figure1/scripts/01_make_fmost_target_prior.py` uses sheets **5/6/7** (`5a_SCPN/PT`, `5b_CPN/IT`, `5c_CThPN/CT`). The corrected tables reproduce the Figure 1B–D numbers (e.g. CP target 58% CPN / 25% SCPN / 17% CThPN; VTA 99% SCPN). See [docs/KNOWN_ISSUES_AND_FIXES.md](docs/KNOWN_ISSUES_AND_FIXES.md).
- **Figure 1I label check:** the TIFF appears to show `VIS only = 23` and `SSp+PFC = 98`; the CPN_like `B_sharegene_membership.csv` table gives `VIS only = 98` and `SSp+PFC = 23` (patterns `1` and `110`). Please confirm whether the labels or the pattern order in the final Illustrator figure were swapped before submission.
- **fMOST target prior was not used for developmental candidate ranking**; it is an independent annotation/prior used for B–D and later interpretation. Discovery streams and validation are described in [METHODS.md](docs/METHODS.md).
- **Figure 2 gene pages** were generated for all 25 genes (`figure2/scripts/02_integrated_gene_pages.py`); the assembled Figure 2 uses four pages (CDH2, RELN, DCC, CDH11) plus A/B. The final dashed zoom boxes/annotations were added in Illustrator.
- **Known positives:** the 25 genes are the known wiring/SFARI/GO_AXON core, not a novel-candidate discovery set; they are validation/positive-control genes.
- **Large data:** not in this repository. See [DATA_AVAILABILITY.md](docs/DATA_AVAILABILITY.md) before uploading or sharing.

## Citation

Please complete `CITATION.cff` with the author list, journal and DOI after acceptance. Until then cite this repository as:

> Perturb-seq axon-address mapping analysis code (Figure 1–2), 2026. Unpublished analysis code.

## License

No license has been selected yet. Add a license (e.g. MIT for code, CC-BY-4.0 for documentation) before making the repository public; see [docs/GITHUB_UPLOAD_GUIDE.md](docs/GITHUB_UPLOAD_GUIDE.md).
