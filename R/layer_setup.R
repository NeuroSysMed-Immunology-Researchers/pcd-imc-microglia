# Shared by 03-clustering, 04-cerebellar_layers, 07-group_composition, 08-purkinje_border,
# 11-spacing_nearest_neighbour and 13-tcells_imc.

# Cluster order. CX1-CX3 are excluded from microglial analyses.
cluster_order <- c(paste0("C", 1:15), paste0("CX", 1:3))
mg_excluded   <- c("CX1", "CX2", "CX3")
order_levels  <- setdiff(cluster_order, mg_excluded)   # 15 microglial clusters

# Layer outlines (molecular, granular, white matter), drawn in Fiji: one folder per ROI.
roi_dir     <- "data/layer_outlines"
sample_dirs <- list.dirs(roi_dir, full.names = TRUE, recursive = FALSE)

roi_to_polygon <- function(roi) {
  if (roi$strType == "oval") {
    cx <- (roi$left + roi$right) / 2
    cy <- (roi$top  + roi$bottom) / 2
    rx <- (roi$right  - roi$left) / 2
    ry <- (roi$bottom - roi$top ) / 2
    theta <- seq(0, 2 * pi, length.out = 200)
    list(x = cx + rx * cos(theta), y = cy + ry * sin(theta))
  } else if (roi$strType == "rect") {
    list(x = c(roi$left, roi$right, roi$right, roi$left),
         y = c(roi$top,  roi$top,   roi$bottom, roi$bottom))
  } else {
    list(x = roi$coords[, 1], y = roi$coords[, 2])
  }
}

region_from_filename <- function(fname) {
  fname <- tolower(fname)
  if      (grepl("^molecular",   fname)) "molecular"
  else if (grepl("^granular",    fname)) "granular"
  else if (grepl("^whitematter", fname)) "whitematter"
  else NA_character_
}

# Three groups: Control, PCD_1, PCD_2–4
make_group3 <- function(grp, pid) factor(
  dplyr::case_when(grp == "Control" ~ "Control",
                   pid == "PCD_1"   ~ "PCD_1",
                   TRUE             ~ "PCD_2–4"),
  levels = c("Control", "PCD_1", "PCD_2–4"))
