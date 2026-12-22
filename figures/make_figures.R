#!/usr/bin/env Rscript
# Builds the paper figures as PDFs in output/figures/.
#
#   Rscript figures/make_figures.R              # all figures
#   Rscript figures/make_figures.R Fig3 FigS1   # only these
#
# One builder per figure:
#
#   Fig1.Rmd   UMAPs, marker heatmap, example objects
#   Fig2.Rmd   cluster composition per patient and group
#   Fig3.Rmd   layers and the Purkinje cell layer
#   Fig4.Rmd   ferritin-L+ clusters
#   FigS1.Rmd  representative marker stainings
#   FigS2.Rmd  segmentation quality and object morphology
#   FigS3.Rmd  vessel proximity and neighbourhood interactions
#   FigS4.Rmd  CD8+ T cells (IHC and IMC)
#
# Inputs: output/ from the analysis notebooks, and data/ (see data/README.md).
# Each figure runs in a fresh R session. A builder writes its PDF only when the option
# imc.save_figures is TRUE (set here).

# Paths are relative to the project folder (the folder with pcd-imc-microglia.Rproj).
.root <- normalizePath(getwd())
while (!file.exists(file.path(.root, "pcd-imc-microglia.Rproj")) && dirname(.root) != .root) .root <- dirname(.root)
setwd(.root)

builders <- c("Fig1", "Fig2", "Fig3", "Fig4", "FigS1", "FigS2", "FigS3", "FigS4")
want <- commandArgs(trailingOnly = TRUE)
if (length(want)) {
  bad <- setdiff(want, builders)
  if (length(bad)) stop("unknown figure(s): ", paste(bad, collapse = ", "),
                        "\nchoose from: ", paste(builders, collapse = " "))
  builders <- intersect(builders, want)
}
if (!file.exists("output/spe.rds")) stop("output/spe.rds not found: run the analysis notebooks first")
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

run_one <- function(b) {
  code <- sprintf(paste(
    'invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))',     # keeps µ, ±, δ, ² in labels
    'options(imc.save_figures = TRUE)',
    'pdf(NULL); dev.control(displaylist = "enable")',          # some panels need a recording device
    'knitr::opts_chunk$set(error = FALSE, fig.path = file.path(tempdir(), "fig-"))',
    'knitr::knit("figures/%s.Rmd", output = tempfile(fileext = ".md"), quiet = TRUE, envir = globalenv())',
    sep = "; "), b)
  t0  <- Sys.time()
  log <- file.path(tempdir(), paste0(b, ".log"))
  ok  <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)),
                 stdout = log, stderr = log) == 0
  out <- file.path("output/figures", paste0(b, ".pdf"))
  ok  <- ok && file.exists(out) && file.mtime(out) >= t0
  cat(sprintf("%-6s %s  (%.0f s)\n", b, if (ok) paste("->", out) else "FAILED",
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (!ok) cat("       last lines of the log (", log, "):\n",
               paste0("       ", tail(readLines(log, warn = FALSE), 8), collapse = "\n"), "\n", sep = "")
  ok
}

res <- vapply(builders, run_one, logical(1))
if (!all(res)) quit(status = 1)
cat("\nAll done.\n")
