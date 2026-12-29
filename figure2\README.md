# Figure 2 — code and panel map

See [../docs/FIGURE2_PANEL_CODE_MAP.md](../docs/FIGURE2_PANEL_CODE_MAP.md) and [../docs/FIGURE_LEGENDS.md](../docs/FIGURE_LEGENDS.md).

## A–B: SFARI / GO_AXON / co-disease intersection

Script: `scripts/01_sfari_intersection_venn_upset.py`

- A: three-set Venn `Developmental 279 ∩ SFARI 1,230 ∩ GO_AXON 257` (25 all-three).
- B: exact six-disease patterns among the 73 Dev∩SFARI genes (UpSet-style).
- Also writes `SFARI_overlap_73_genes.csv`, `SFARI_disease_overlap_summary.csv`, `SFARI_73_disease_patterns.csv`, `SFARI_1230_disease_patterns.csv`, `SFARI_intersection_summary.csv`.
- Source tables: `../data/sfari/`, `../data/discovery/E_address_gated_candidates.csv`; SFARI master CSV external.

## C–N: integrated per-gene validation

Script: `scripts/02_integrated_gene_pages.py`

- One 3-data page per gene (all 25 genes): single-cell region×age (A), Stereo cortex vs non-cortex (B), Stereo spatial maps across all six stages (C).
- Final Figure 2 uses **CDH2** (C–E; page 12), **RELN** (F–H; page 20), **DCC** (I–K; page 6), **CDH11** (L–N; page 16).
- Reproduced component PDFs: `figures_reproduced/Figure2_{CDH2,RELN,DCC,CDH11}_integrated_page.pdf`.
- Dashed vertical guides / zoom boxes in the final TIFF were added in Illustrator.

## Supporting Stereo-seq and pseudobulk code

`scripts/supporting/`:

- `01_extract_stereo_all6.py` — extract 25-gene log-normalized expression from six processed Stereo-seq h5ad objects.
- `02_stereo_all6_plots.py` — all-stage cortical heatmap/trajectories and spatial maps.
- `03_local_pseudobulk.py` — local single-cell pseudobulk region × age panels.

Processed Stereo-seq h5ad inputs and extracted NPZ files are external (see `../docs/DATA_AVAILABILITY.md`). Processed `X` is already log-normalized; do not re-normalize. Cortical definitions and caveats are in `../docs/METHODS.md` and `../docs/FIGURE2_PANEL_CODE_MAP.md`.

## Reproduced files

- `figures_reproduced/Figure2A_Venn_SFARI_GO_AXON.pdf`
- `figures_reproduced/Figure2B_UpSet_73genes.pdf`
- `figures_reproduced/Figure2_CDH2_integrated_page.pdf`
- `figures_reproduced/Figure2_RELN_integrated_page.pdf`
- `figures_reproduced/Figure2_DCC_integrated_page.pdf`
- `figures_reproduced/Figure2_CDH11_integrated_page.pdf`
