# Known issues, fixes and items to confirm before upload/submission

## 1. fMOST target-prior workbook sheet mapping — **fixed**

The original local `make_source_target_prior.py` read workbook sheets **6, 7, 8** and labelled them `SCPN`, `CPN_like`, `CThPN`. The actual workbook sheets are:

| Sheet index | Sheet | Correct class |
|---:|---|---|
| 5 | `5a_SCPN/PT` | SCPN |
| 6 | `5b_CPN/IT` | CPN_like |
| 7 | `5c_CThPN/CT` | CThPN |
| 8 | `5d_all mature` | all classes (not used) |

This shifted the class labels by one in the old `source_group_class_target_prior_long.csv` / `_top.csv`. The corrected script in this repository is:

`figure1/scripts/01_make_fmost_target_prior.py`

It reads sheets **5, 6, 7**, writes to `data/fmost/`, and reproduces the Figure 1B–D composition numbers, for example:

- CP-I/CP-C: CPN 58% / SCPN 25% / CThPN 17%
- VTA-I: SCPN 99%
- LHA-I: SCPN 84% + CThPN 13%
- ACB-I: CPN 75% / SCPN 23%

The target-prior columns in `data/pseudobulk/pseudobulk_group_summary_projection.csv` were updated from the corrected top table. Target prior was **not used in developmental candidate ranking**; it is an independent annotation/prior.

## 2. Figure 1I label/order discrepancy — **please confirm**

Figure 1I bars and the CPN_like `B_sharegene_membership.csv` pattern counts:

| Pattern | Definition | CPN_like count |
|---|---|---:|
| 100 | SSp only | 139 |
| 10 | PFC only | 82 |
| 1 | VIS only | **98** |
| 110 | SSp+PFC | **23** |
| 101 | SSp+VIS | 7 |
| 11 | PFC+VIS | 64 |
| 111 | All 3 | 31 |

The TIFF appears to print **23** above the third bar (`VIS only`?) and **98** above the fourth (`SSp+PFC`?). This looks like a label/order swap in the final Illustrator layout relative to the membership table. Confirm and correct the labels/order before submission. The code in `04_discovery_publication_ABC.py` (Fig09a) plots patterns in the order `[100,10,1,110,101,11,111]` for each class.

## 3. Final figure layouts are Illustrator-edited

- Figure 1 and Figure 2 final TIFFs were assembled/annotated in Adobe Illustrator.
- Code reproduces data-driven components (single panels/heatmaps/trajectories/maps), not final letters, crops, dashed guides, zoom boxes or selective panel subsets.
- Figure 1H uses only the CPN_like panel of `Fig08a_DEG_volcano_class`; Figure 1N uses Tcf4 and Robo1 from the 20-panel `Fig12c_provisional20_trajectories`; Figure 1I depends on label check above.
- Figure 2C–N use four of the 25 integrated gene pages (CDH2, RELN, DCC, CDH11) plus zoom/dashed annotations added in Illustrator. A–B are the three-set Venn and 73-gene UpSet.

## 4. Known-positive framing

The 25 genes are known wiring / SFARI / GO_AXON genes; Figure 2 validation is positive-control/descriptive, **not novel-candidate discovery** and not causal. Do not describe them as newly discovered address genes.

## 5. Data/scale caveats

- Stereo-seq processed `X` is already log-normalized; scripts use it directly. Do not re-normalize.
- Cross-stage Stereo comparisons are confounded by P1 bin100, P7 bin50, E16.5 cell-bin and whole-embryo E12.5/E14.5 sections; no p-values; early cortical spots are sparse (491/751).
- SFARI symbols matched case-insensitively without formal mouse–human ortholog translation; 73 Dev∩SFARI / 25 Dev∩SFARI∩GO_AXON are symbol-match numbers.
- Co-disease flags from GeneCards are not clinical gold standard; ID/Autism overlap strongly.
- Discovery p-values/FDR are pseudobulk group-level exploratory (43 groups; not 43 independent donors); donor/sample-level validation is separate.
- fMOST target prior is class/source-group-level; LHA/VTA prior is PFC-dominant.

## 6. Before GitHub public release

- Add a license (MIT/BSD for code; CC-BY for docs) and complete `CITATION.cff` author list/DOI.
- Confirm no raw/restricted data uploaded; fill accession/DOI in `DATA_AVAILABILITY.md`.
- Check absolute paths in copied scripts; replace with local environment variables or edit `BASE/DATA/RES/FIG` constants.
- Confirm Figure 1I labels in the final TIFF.
