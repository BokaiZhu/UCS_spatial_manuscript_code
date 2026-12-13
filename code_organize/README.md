# UCS CosMx Spatial Manuscript — Analysis Code

Code accompanying the manuscript:  
**"The Tumor-Immune Spatial Organization of Uterine Carcinosarcoma is Shaped by Molecular Subtype"**

---

## Data

Processed data files required to run this code are deposited on Zenodo: https://doi.org/10.5281/zenodo.19828315

Place all downloaded data files in a `data/` folder at the same level as the figure folders (`code_organize/data/`).

---

## Structure

| Folder | Figure | Description |
|---|---|---|
| `general_upstream/` | — | RNA processing and clustering |
| `fig1/` | Fig 1 | RNA and protein UMAPs, MaxFuse integration |
| `fig2/` | Fig 2 | Cell type frequency, spatial interaction, MESA |
| `fig3/` | Fig 3 | Protein cellular neighborhood (CN) analysis |
| `fig4/` | Fig 4 | Macrophage cNMF, MoMac-VERSE scoring, MiloR |
| `fig5/` | Fig 5 | EMT scoring, COMMOT ligand-receptor analysis |
| `legacy/` | — | Archived scripts, not used in final figures |

---

## Revision (December 2026)

- `fig4/MPHDC_momacverse_score.Rmd` (Fig. 4G): module-score columns are renamed in explicit order. The earlier `grep` also matched already-renamed columns when the chunk was re-run, which put the names on the wrong scores (the published Fig. 4G repeated the cluster_13 panel as cluster_4).
- `fig4/miloR_Run.Rmd` (Fig. 4A-D): the milo run excludes the one patient without a molecular subtype (`acc != '15167'`), as in the run behind the figures.
- `fig4/fig4B_milo_beeswarm_compartment_reorder.R`: Fig. 4B with cell types ordered by compartment.
- `fig5/LR_CN_FOVplot.ipynb` (Fig. 5C): milo cell-state labels are placed on the right cells (1-based R row index; cells matched by FOV and cell label). Triangles: red = enriched in p53abnl, blue = enriched in p53-WT, as in the rest of the paper.
- `fig5/EMT_hallmark_fig5AB.R` with `hallmark_emt_msigdb.txt`: Fig. 5A/B with the HALLMARK EMT score used in the revised manuscript (replaces the 76-gene score in `EMT_related.Rmd`).
- Patient UCS_0089 is p53abnl (pathology review). The deposited processed data still code it MMRd; a corrected Zenodo version will follow. Until then, subtype-grouped figures run from these scripts place UCS_0089 with MMRd / p53-WT.

---

## Requirements

**R packages:** Seurat, miloR, ggplot2, patchwork, dplyr, FNN, rstatix, ggridges  
**Python packages:** scanpy, commot, cnmf, anndata, pandas, numpy, matplotlib, seaborn, scipy

---

## Contact

Bokai Zhu — bz263@cornell.edu
