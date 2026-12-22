# Microglial clusters in paraneoplastic cerebellar degeneration: analysis code

Code for *Microglial Clusters in Paraneoplastic Cerebellar Degeneration Mapped by Imaging
Mass Cytometry* (Gerking et al.). Imaging mass cytometry (IMC) of cerebellum from 3 controls
and 4 patients with anti-Yo paraneoplastic cerebellar degeneration (PCD), 37 regions of
interest (ROIs). The notebooks produce every result, figure and Table 1 of the paper.

The data are not included (see `data/README.md`).

## Layout

```
pcd-imc-microglia.Rproj   marks the project folder; every path is relative to it
analysis/                 analysis notebooks, run in numbered order
figures/                  one builder per figure, make_figures.R, table1.R
R/                        shared helpers: layer_setup.R (layers, groups, cluster order),
                          vessels.R (vessel masks), stats.R (Cliff's δ), load_images.R
segmentation/             ilastik + CellProfiler pipelines used with steinbock (see its README)
data/                     input data (not included, see data/README.md)
output/                   everything the code writes (created on the first run)
```

## Run order

| # | Notebook | What it does | Writes to `output/` |
|---|---|---|---|
| 01 | `read_data` | Reads steinbock output into a SpatialExperiment, metadata, arcsinh transform, colours | `spe.rds`, `masks.rds` |
| 02 | `quality_control` | Age per patient, image- and object-level SNR, size cut-offs, UMAP/t-SNE | `spe.rds`, `spe_qc.rds` |
| 03 | `clustering` | PhenoGraph clustering (k = 50, TMEM119 × 2), robustness to k and seed, 10–600 µm² size filter, cluster means | `spe.rds`, `expression_per_cluster_micmac_clipped.csv` |
| 04 | `cerebellar_layers` | Layer assignment and layer areas, groups Control / PCD_1 / PCD_2–4 | `spe.rds`, `layer_areas.rds` |
| 05 | `neighbourhood_interactions` | 10-nearest-neighbour graph, label-permutation interaction test | `neighbourhood_inter.rds` |
| 06 | `vessel_proximity` | Distance to α-SMA⁺ vessels, enrichment within 20 µm (per ROI and per ROI × layer) | `vessel_forest.rds`, `vessel_patient_rate.rds` |
| 07 | `group_composition` | PERMANOVA on patient composition, ROI pooling | (none) |
| 08 | `purkinje_border` | Signed distance to the Purkinje cell layer, tissue-normalised density | `spe.rds`, `tissue_pixels.rds`, `pn_norm_density.rds` |
| 09 | `object_morphology` | Nucleate/anucleate objects and solidity classes | `morph_cells.rds` |
| 10 | `merged_objects` | Nuclei per object, merged objects, composition without them | `seg_qc.rds` |
| 11 | `spacing_nearest_neighbour` | Nearest-neighbour index (random sequential inhibition null), grey-matter merge rate | (none) |
| 12 | `purkinje_border_per_patient` | Density near the Purkinje cell layer per patient | (none) |
| 13 | `tcells_imc` | IMC T-cell density per ROI, per layer and near vessels | `tcells/tcell_imc_panels.rds` |
| 14 | `tcells_ihc` | Whole-section CD8 IHC density | `tcells/tcell_fig_panels.rds` |
| 15 | `tcells_neighbourhood` | Microglial clusters next to manually annotated T cells (10-NN permutation test) | (none) |

Then:

```
Rscript figures/make_figures.R      # output/figures/Fig1.pdf ... FigS4.pdf
Rscript figures/table1.R            # output/figures/Table1.docx
```

Each notebook starts from the files written by the notebooks before it, so knit them one
at a time in this order (RStudio, or `rmarkdown::render("analysis/01-read_data.Rmd")`).
Random seeds are set in the code, so a rerun gives the same results.

## Software

R 4.6, Bioconductor 3.23 (imcRtools, cytomapper, SpatialExperiment, Rphenograph and others,
exact versions in `renv.lock`, install them with `renv::restore()`). Image processing and segmentation outside R: steinbock 0.16.3,
ilastik 1.3.3post3, CellProfiler 4.2.5.

## Credit and licence

Notebooks 01–03 are adapted from the IMC data analysis workflow of the Bodenmiller group
(Windhager J, Zanotelli VRT, Schulz D, et al. An end-to-end workflow for multiplexed image
processing and analysis. *Nat Protoc* 2023;18:3565–3613;
https://github.com/BodenmillerGroup/IMCDataAnalysis). Segmentation used steinbock
(https://github.com/BodenmillerGroup/steinbock) and its CellProfiler pipelines. Both are MIT
licensed. This code is released under the MIT licence (`LICENSE`), which keeps their
copyright notice.
