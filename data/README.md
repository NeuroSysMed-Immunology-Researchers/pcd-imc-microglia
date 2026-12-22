# Input data (not included)

The data are not public. Place them here with these names; the code reads nothing else.

```
data/
├── sample_metadata.csv            one row per ROI: sample_id, Patient_ID, Group_ID, ...
├── steinbock/                     steinbock 0.16.3 output
│   ├── ome/                       multichannel images (.ome.tiff)
│   ├── masks/                     cell masks (CellProfiler)
│   ├── intensities/  regionprops/
│   ├── panel.csv
│   └── images.csv
├── nuclear_masks/                 nuclear masks (ilastik + CellProfiler on the DNA channels)
├── vessel_probabilities/          α-SMA vessel probability maps (ilastik), 0.5 µm/pixel
├── layer_outlines/                one folder per ROI with Fiji .roi outlines:
│                                  molecular*, granular*, whitematter*
├── tcell_outlines_imc/            manual CD8a⁺ T-cell outlines (Fiji ROI sets, one .zip per ROI)
├── cd8_ihc_qupath/measurements.tsv  QuPath 0.5.1 export of the CD8 IHC whole sections
└── figure_images/                 fixed images placed into the figures, one folder per panel:
    ├── Fig1A/                     IMC workflow schematic
    ├── Fig3G/                     H&E sections (Ctrl_3, PCD_1, PCD_4)
    ├── FigS1A/                    MS cerebellar cortex, one .tiff per marker
    ├── FigS1CD/                   cerebellum and tonsil validation rows
    ├── FigS2/                     example C15 object (markers and DNA)
    └── FigS4/                     CD8 IHC tiles and IMC T-cell images
```
