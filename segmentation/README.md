# Segmentation pipelines

Object, nuclear and vessel segmentation were run with the steinbock toolkit (v0.16.3,
Docker) on the raw IMC (.mcd) files, using ilastik (v1.3.3post3) pixel classifiers and
CellProfiler (v4.2.5). The R analysis in `analysis/` starts from their output
(see `data/README.md`).

| Folder | Used for | Files |
|---|---|---|
| `microglia/` | Microglial object masks. Classifier trained on HexB, CD45, CD68, TMEM119, CD11b, HLA-DR and IBA1 (the `ilastik` column of `panel.csv`). Objects outside 4–50 µm in diameter are discarded. | `panel.csv`, `pixel_classifier.ilp`, `cell_segmentation.cppipe` |
| `nuclei/` | Nuclear masks from the DNA channels, overlaid on the object masks to flag merged objects (`10-merged_objects`). | `panel.csv`, `pixel_classifier.ilp`, `cell_segmentation.cppipe` |
| `vessels/` | α-SMA vessel probability maps. These are thresholded in R (`06-vessel_proximity`), so there is no CellProfiler step. | `panel.csv`, `pixel_classifier.ilp` |

The `.ilp` files hold the trained classifier and the pixel labels only, not the images.

## steinbock commands

Run once per folder, with that folder's `panel.csv`, `pixel_classifier.ilp` and
`cell_segmentation.cppipe` in the steinbock data directory. These follow the standard
steinbock ilastik workflow. Options not listed are steinbock defaults.

```bash
alias steinbock="docker run -v $(pwd):/data -u $(id -u):$(id -g) ghcr.io/bodenmillergroup/steinbock:0.16.3"

steinbock preprocess imc images              # hot-pixel filter: default
steinbock classify ilastik prepare --cropsize 200   # 200 (microglia), 400 (nuclei), 800 (vessels)
steinbock classify ilastik run
steinbock segment cellprofiler prepare       # microglia and nuclei only
steinbock segment cellprofiler run
steinbock measure intensities
steinbock measure regionprops
```

The neighbour graph for the analysis is built in R (`05-neighbourhood_interactions`),
so `steinbock measure neighbors` is not needed.
