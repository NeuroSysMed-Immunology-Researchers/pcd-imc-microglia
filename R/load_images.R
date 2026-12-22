# load_images_subset(): read the steinbock images (data/steinbock/ome/) for some sample_ids,
# with channel names from spe. Used by 02-quality_control and figures/Fig3.Rmd.
# One image at a time (SerialParam): each OME-TIFF is ~300 MB.
load_images_subset <- function(ids, spe) {
  paths <- file.path("data/steinbock/ome", paste0(ids, ".ome.tiff"))
  imgs  <- cytomapper::loadImages(paths[file.exists(paths)], BPPARAM = BiocParallel::SerialParam())
  cytomapper::channelNames(imgs) <- rownames(spe)
  names(imgs) <- sub("\\.ome$", "", names(imgs))
  S4Vectors::mcols(imgs) <- S4Vectors::DataFrame(sample_id = names(imgs))
  imgs
}
