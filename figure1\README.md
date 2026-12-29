# Figure 1 — code and panel map

See [../docs/FIGURE1_PANEL_CODE_MAP.md](../docs/FIGURE1_PANEL_CODE_MAP.md) for the full A–N panel-to-code map and [../docs/FIGURE_LEGENDS.md](../docs/FIGURE_LEGENDS.md) for legends.

## E–N (developmental discovery) — code

| Panel | Script | Section | Key data |
|---|---|---|---|
| E–G | `scripts/03_umap_s1_unified.py` | PFC/SSp/VIS UMAP | `data/umap/`; server UMAP tables/h5ad |
| H | `scripts/04_discovery_publication_ABC.py` | `Fig08a` | `data/discovery/A_deg_class_age_stats.csv` |
| I | `scripts/04_discovery_publication_ABC.py` | `Fig09a` | `data/discovery/B_sharegene_membership.csv` |
| J | `scripts/05_discovery_publication_CHIJ.py` | `Fig11a` | WGCNA results in `data/discovery/` |
| K | `scripts/04_discovery_publication_ABC.py` | `Fig10c` | `data/discovery/D_temporal_*` |
| L | `scripts/04_discovery_publication_ABC.py` | `Fig09b` | `data/discovery/B_sharegene_*` |
| M | `scripts/05_discovery_publication_CHIJ.py` | `Fig14` | `data/discovery/G_enrichr_strong.csv` |
| N | `scripts/05_discovery_publication_CHIJ.py` | `Fig12c` | provisional-20 table + pseudobulk matrix |

`scripts/upstream/` contains the analysis that generated the discovery tables (matrix prep → WGCNA → DEG/sharegene/temporal → hubs → integration → donor validation → Enrichr).

## A–D (fMOST target composition)

- `scripts/01_make_fmost_target_prior.py` — corrected workbook sheet mapping (5/6/7); writes `../data/fmost/`.
- `scripts/02_plot_fmost_target_composition.py` — reproduces Figure 1B (stacked class composition) and C–D (target × source-group dot matrices) as vector PDFs under `figures_reproduced/`.

## Run notes

```bash
# from repo root, example for the locally reproducible fMOST panels:
python figure1/scripts/01_make_fmost_target_prior.py
python figure1/scripts/02_plot_fmost_target_composition.py
```

The discovery publication scripts (`04_`, `05_`) and UMAP script (`03_`) are archived original versions with absolute server paths; edit the `BASE`, `DATA`, `RES`, `FIG` constants and provide the intermediate files listed in `../docs/DATA_AVAILABILITY.md`.

## Reproduced files

- `figures_reproduced/Figure1B_fmost_target_class_composition.pdf/png`
- `figures_reproduced/Figure1CD_fmost_target_source_dotmatrix.pdf/png`

The final Figure 1 TIFF is an Illustrator assembly of panel components; see `../docs/KNOWN_ISSUES_AND_FIXES.md` (including the Figure 1I label check).
