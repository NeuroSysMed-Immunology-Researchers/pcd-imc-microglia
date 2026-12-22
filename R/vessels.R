# Alpha-SMA vessel mask and distance to the nearest vessel. Used by 06-vessel_proximity and 13-tcells_imc.

vessel_prob_dir <- "data/vessel_probabilities"   # ilastik probability maps, 0.5 µm per pixel
VESSEL_THR      <- 0.1                           # vessel probability threshold
MIN_VESSEL_UM2  <- 10                            # smaller vessel objects are dropped
NEAR_VESSEL_UM  <- 20                            # "near a vessel"
EXCLUDE_ROIS    <- "TMA1_016"                    # vessels cropped out during segmentation

# Vessel probability of one ROI: the class with the lowest mean probability (vessels are sparse).
read_vessel_prob <- function(roi) {
  im <- tiff::readTIFF(file.path(vessel_prob_dir, paste0(roi, ".tiff")), all = TRUE)
  if (is.list(im)) im[[which.min(vapply(im, mean, 0))]]
  else if (length(dim(im)) == 3) im[, , which.min(apply(im, 3, mean))]
  else im
}

# Distance (µm) from points on the 1 µm image grid (x = column, y = row) to the nearest vessel,
# plus the ROI's vessel count and area. grid_px is the image size in pixels.
vessel_distance <- function(roi, x, y, grid_px = 1200) {
  prob <- read_vessel_prob(roi)
  sf   <- nrow(prob) / grid_px                    # probability pixels per µm
  lab  <- EBImage::bwlabel(prob > VESSEL_THR)
  ves  <- matrix(lab %in% which(tabulate(lab) >= MIN_VESSEL_UM2 * sf^2), nrow(lab), ncol(lab))
  dm   <- as.matrix(EBImage::distmap(!ves))
  r    <- pmin(pmax(round(y * sf) + 1, 1), nrow(dm))
  c    <- pmin(pmax(round(x * sf) + 1, 1), ncol(dm))
  list(dist            = dm[cbind(r, c)] / sf,
       n_vessels       = max(EBImage::bwlabel(ves)),
       vessel_area_mm2 = sum(ves) / sf^2 / 1e6)
}
