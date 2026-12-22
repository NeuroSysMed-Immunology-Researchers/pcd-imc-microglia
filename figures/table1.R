#!/usr/bin/env Rscript
# Builds Table 1 as output/figures/Table1.docx.
#
#   Rscript figures/table1.R
#
# Computed from output/spe.rds:
#   n            objects per cluster, all patients
#   Ctrl (%)     median over the 3 controls of each patient's % of microglial objects
#   PCD_1 (%)    PCD_1's own %
#   PCD_2–4 (%)  median over PCD_2, PCD_3, PCD_4
#   Percentages are of the 15 microglial clusters. Family rows: summed n, and the same
#   medians of each patient's summed family %.
#
# Marker identity and family are curated by hand and checked against the per-cluster z-scores
# (output/expression_per_cluster_micmac_clipped.csv, from 03-clustering): high = z >= +0.5,
# low = z <= -0.5, + = in between, - = mean arcsinh <= 0.20. Disagreements are printed.
#
# Needs SpatialExperiment and the system `zip`; the .docx is written as plain XML.

# Paths are relative to the project folder (the folder with pcd-imc-microglia.Rproj).
.root <- normalizePath(getwd())
while (!file.exists(file.path(.root, "pcd-imc-microglia.Rproj")) && dirname(.root) != .root) .root <- dirname(.root)
setwd(.root)

invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # keeps –, −, ≥, ≤ as real characters
suppressPackageStartupMessages(library(SpatialExperiment))
stopifnot(file.exists("output/spe.rds"))
out_file <- "output/figures/Table1.docx"

clusters <- paste0("C", 1:15)

# ---- 1. curated annotation (marker identity: defining marker first, bold) ----
annot <- data.frame(
  cluster = clusters,
  identity = c(
    "HexBhigh, HLA-DRlow, IBA1low, CD68−",
    "HLA-DRhigh, IBA1+",
    "HLA-DRhigh, CD11bhigh, GPNMBhigh, IBA1low",
    "IBA1high, TMEM119high, HLA-DRhigh",
    "HLA-DRhigh, CX3CR1high, IBA1low",
    "CD11bhigh, IBA1high, HexBhigh",
    "IBA1high, HLA-DRlow, CD68−",
    "TMEM119high, IBA1+",
    "Ferritin-Lhigh, IBA1high, CD68+, HexB+",
    "CD68high, IBA1high, HLA-DRlow",
    "CD68high, IBA1low, HLA-DRlow",
    "HLA-DRhigh, IBA1low, CD68−",
    "GPNMBhigh, Ferritin-Lhigh, HexBhigh, IBA1low, CD68low",
    "Ferritin-Lhigh, CD68high, IBA1low, HexB+",
    "CD68high, IBA1low, CX3CR1high"),
  family = c(
    "Resident / homeostatic", "HLA-DR+ IBA1+ antigen-presenting", "HLA-DR+ IBA1low",
    "HLA-DR+ IBA1+ antigen-presenting", "HLA-DR+ IBA1low", "Resident / homeostatic",
    "Resident / homeostatic", "Resident / homeostatic", "Ferritin-L+ iron-handling",
    "CD68+ phagocytic", "CD68+ phagocytic", "HLA-DR+ IBA1low", "GPNMB+ DAM-like",
    "Ferritin-L+ iron-handling", "CD68+ phagocytic"),
  stringsAsFactors = FALSE)

# ---- 2. abundance from spe.rds -----------------------------------------------
spe <- readRDS("output/spe.rds")
cd  <- data.frame(cluster = as.character(spe$cluster_celltype),
                  patient = as.character(spe$Patient_ID),
                  group   = as.character(spe$Group_ID))
n_all <- table(factor(cd$cluster, levels = clusters))

mg  <- cd[cd$cluster %in% clusters, ]
pct <- 100 * prop.table(table(factor(mg$patient), factor(mg$cluster, levels = clusters)), 1)
patients <- rownames(pct)
ctrl <- patients[patients %in% unique(mg$patient[mg$group == "Control"])]
pcd_2_4 <- setdiff(patients, c(ctrl, "PCD_1"))
stopifnot(length(ctrl) == 3, "PCD_1" %in% patients, length(pcd_2_4) == 3)

med <- function(p) apply(pct[p, , drop = FALSE], 2, median)
tab <- data.frame(cluster  = clusters,
                  n        = as.integer(n_all[clusters]),
                  ctrl     = med(ctrl)[clusters],
                  pcd1     = pct["PCD_1", clusters],
                  pcd_2_4  = med(pcd_2_4)[clusters])
fmt <- function(x) ifelse(x > 0 & x < 0.05, "<0.1", formatC(x, format = "f", digits = 1))

# family order and members as in the paper
fam_order <- c("Resident / homeostatic", "HLA-DR+ IBA1+ antigen-presenting", "HLA-DR+ IBA1low",
               "Ferritin-L+ iron-handling", "CD68+ phagocytic", "GPNMB+ DAM-like")
stopifnot(setequal(fam_order, annot$family))
fam_of <- setNames(annot$family, annot$cluster)
fam_pct <- sapply(fam_order, function(f) rowSums(pct[, names(fam_of)[fam_of == f], drop = FALSE]))
fam_tab <- data.frame(family  = fam_order,
                      n       = sapply(fam_order, function(f) sum(tab$n[fam_of[tab$cluster] == f])),
                      ctrl    = apply(fam_pct[ctrl, , drop = FALSE], 2, median),
                      pcd1    = fam_pct["PCD_1", ],
                      pcd_2_4 = apply(fam_pct[pcd_2_4, , drop = FALSE], 2, median))

# ---- 3. check the marker labels against the data -----------------------------
ex <- read.csv("output/expression_per_cluster_micmac_clipped.csv", check.names = FALSE)
ex <- ex[match(clusters, ex$cluster), ]
mcols <- setdiff(names(ex), c("cluster", "n_cells"))
mname <- sub("^[0-9]+[A-Za-z]+_", "", mcols)               # "150Nd_HexB" -> "HexB"
mname[mname == "Ferritin"] <- "Ferritin-L"
m  <- as.matrix(ex[, mcols]); colnames(m) <- mname; rownames(m) <- clusters
z  <- scale(m)                                              # per marker, across the 15 clusters
call_level <- function(cl, mk) {
  if (m[cl, mk] <= 0.20) return("−")
  if (z[cl, mk] >= 0.5)  return("high")
  if (z[cl, mk] <= -0.5) return("low")
  "+"
}
problems <- character()
for (i in seq_along(clusters)) {
  for (tok in trimws(strsplit(annot$identity[i], ",")[[1]])) {
    mk  <- sub("(high|low|\\+|−)$", "", tok)
    lab <- sub(paste0("^", gsub("([+.-])", "\\\\\\1", mk)), "", tok)
    if (!mk %in% mname) { problems <- c(problems, sprintf("%s: unknown marker %s", clusters[i], mk)); next }
    got <- call_level(clusters[i], mk)
    if (got != lab) problems <- c(problems, sprintf("%s %s: table says '%s', data gives '%s' (mean %.2f, z %+.2f)",
                                                    clusters[i], mk, lab, got, m[clusters[i], mk], z[clusters[i], mk]))
  }
}
if (length(problems)) {
  message("Marker labels that disagree with the data:\n  ", paste(problems, collapse = "\n  "))
} else message("All marker labels agree with the z-scores and background threshold.")

# ---- 4. write the .docx --------------------------------------------------------
FONT <- "Times New Roman"; SZ <- 20                        # half-points: 10 pt
esc  <- function(s) { s <- gsub("&", "&amp;", s, fixed = TRUE); s <- gsub("<", "&lt;", s, fixed = TRUE); gsub(">", "&gt;", s, fixed = TRUE) }
rpr  <- function(bold = FALSE, sup = FALSE, size = SZ)
  paste0("<w:rPr><w:rFonts w:ascii=\"", FONT, "\" w:hAnsi=\"", FONT, "\" w:cs=\"", FONT, "\"/>",
         if (bold) "<w:b/><w:bCs/>" else "", if (sup) "<w:vertAlign w:val=\"superscript\"/>" else "",
         "<w:sz w:val=\"", size, "\"/><w:szCs w:val=\"", size, "\"/></w:rPr>")
run  <- function(txt, ...) paste0("<w:r>", rpr(...), "<w:t xml:space=\"preserve\">", esc(txt), "</w:t></w:r>")
# superscript high / low / + / − when they follow a marker name
marker_runs <- function(txt, bold_first = FALSE, size = SZ) {
  parts <- trimws(strsplit(txt, ", ")[[1]]); out <- character()
  for (k in seq_along(parts)) {
    p <- parts[k]; b <- bold_first && k == 1
    words <- strsplit(p, " ")[[1]]
    for (w in seq_along(words)) {
      mt <- regmatches(words[w], regexec("^(.*?)(high|low|\\+|−)$", words[w]))[[1]]
      if (length(mt) == 3 && nchar(mt[2]) > 0) out <- c(out, run(mt[2], bold = b, size = size), run(mt[3], bold = b, sup = TRUE, size = size))
      else out <- c(out, run(words[w], bold = b, size = size))
      if (w < length(words)) out <- c(out, run(" ", bold = b, size = size))
    }
    if (k < length(parts)) out <- c(out, run(", ", size = size))
  }
  paste(out, collapse = "")
}
para <- function(inner, align = "left", before = 0, after = 0)
  paste0("<w:p><w:pPr><w:spacing w:before=\"", before, "\" w:after=\"", after, "\" w:line=\"240\" w:lineRule=\"auto\"/>",
         "<w:jc w:val=\"", align, "\"/></w:pPr>", inner, "</w:p>")
widths <- c(2000, 800, 3626, 866, 866, 868)                # sum = 9026 (A4 portrait, 1" margins)
cell <- function(inner, w, shade = FALSE) paste0("<w:tc><w:tcPr><w:tcW w:w=\"", w, "\" w:type=\"dxa\"/>",
  if (shade) "<w:shd w:val=\"clear\" w:color=\"auto\" w:fill=\"D9D9D9\"/>" else "", "</w:tcPr>", inner, "</w:tc>")
header <- list(c("Cluster"), c("n"), c("Marker identity"),
               c("Ctrl", "(%)"), c("PCD_1", "(%)"), c("PCD_2–4", "(%)"))
big <- function(x) formatC(x, format = "d", big.mark = ",")
hdr <- paste0("<w:tr><w:trPr><w:tblHeader/></w:trPr>",
              paste(vapply(seq_along(header), function(i)
                cell(paste(vapply(header[[i]], function(t) para(run(t, bold = TRUE), "center"), ""), collapse = ""), widths[i]), ""),
                collapse = ""), "</w:tr>")
row_xml <- function(v, shade = FALSE)
  paste0("<w:tr><w:trPr><w:cantSplit/></w:trPr>",
         paste(vapply(seq_along(v), function(j) cell(v[[j]], widths[j], shade), ""), collapse = ""), "</w:tr>")
nums <- function(t, i) list(para(run(fmt(t$ctrl[i])), "center"), para(run(fmt(t$pcd1[i])), "center"),
                            para(run(fmt(t$pcd_2_4[i])), "center"))
cl_row <- function(i)                                       # i = index into clusters / tab / annot
  row_xml(c(list(para(run(tab$cluster[i]), "center"), para(run(big(tab$n[i])), "center"),
                 para(marker_runs(annot$identity[i], bold_first = TRUE))), nums(tab, i)))
rows <- unlist(lapply(seq_along(fam_order), function(k) {
  members <- which(fam_of[clusters] == fam_order[k])
  if (length(members) == 1)                                 # one-cluster family: a single grey row
    return(row_xml(c(list(para(marker_runs(paste0(fam_order[k], " (", clusters[members], ")"))),
                          para(run(big(tab$n[members])), "center"),
                          para(marker_runs(annot$identity[members], bold_first = TRUE))), nums(tab, members)),
                   shade = TRUE))
  c(row_xml(c(list(para(marker_runs(fam_order[k])), para(run(big(fam_tab$n[k])), "center"), para("")),
              nums(fam_tab, k)), shade = TRUE),
    vapply(members, cl_row, ""))
}))
bd  <- function(s) paste0("<w:", s, " w:val=\"single\" w:sz=\"4\" w:space=\"0\" w:color=\"808080\"/>")
tbl <- paste0("<w:tbl><w:tblPr><w:tblW w:w=\"", sum(widths), "\" w:type=\"dxa\"/><w:tblBorders>",
              paste(vapply(c("top", "left", "bottom", "right", "insideH", "insideV"), bd, ""), collapse = ""),
              "</w:tblBorders><w:tblLayout w:type=\"fixed\"/><w:tblCellMar><w:top w:w=\"20\" w:type=\"dxa\"/>",
              "<w:left w:w=\"60\" w:type=\"dxa\"/><w:bottom w:w=\"20\" w:type=\"dxa\"/><w:right w:w=\"60\" w:type=\"dxa\"/>",
              "</w:tblCellMar></w:tblPr><w:tblGrid>",
              paste0("<w:gridCol w:w=\"", widths, "\"/>", collapse = ""), "</w:tblGrid>", hdr, paste(rows, collapse = ""), "</w:tbl>")
title <- para(paste0(run("Table 1. ", bold = TRUE, size = 24),
                     run("Microglial clusters grouped by phenotypic family, with defining markers and abundance per group",
                         size = 24)), after = 120)
cap_txt <- paste0("For each microglial cluster: number of objects (n, all patients), defining markers and abundance. ",
  "Clusters are grouped by marker-based family; grey-shaded rows give the summed n of each family and its abundance ",
  "calculated from the summed share of the family's clusters in each patient. Abundance is the percentage of ",
  "each patient's microglial objects (15 clusters), shown as the median across patients for controls (n = 3) ",
  "and PCD_2–4 (n = 3) and as the single value for PCD_1. Marker annotations are ",
  "based on per-marker z-scores across the 15 clusters (cluster mean minus the mean of all cluster means, divided by ",
  "the SD across clusters): high, z ≥ +0.5; low, z ≤ −0.5; +, intermediate expression close to the cross-cluster ",
  "average; −, at background (mean arcsinh ≤ 0.20).")
caption <- para(run(cap_txt, size = 18), align = "both", before = 60)
NS <- paste0("xmlns:w=\"http://schemas.openxmlformats.org/wordprocessingml/2006/main\" ",
             "xmlns:r=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships\"")
document <- paste0("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n<w:document ", NS, "><w:body>",
  title, tbl, caption,
  "<w:sectPr><w:pgSz w:w=\"11906\" w:h=\"16838\"/><w:pgMar w:top=\"1440\" w:right=\"1440\" w:bottom=\"1440\" ",
  "w:left=\"1440\" w:header=\"709\" w:footer=\"709\" w:gutter=\"0\"/></w:sectPr></w:body></w:document>")
styles <- paste0("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n<w:styles ", NS, "><w:docDefaults><w:rPrDefault><w:rPr>",
  "<w:rFonts w:ascii=\"", FONT, "\" w:hAnsi=\"", FONT, "\" w:cs=\"", FONT, "\" w:eastAsia=\"", FONT, "\"/><w:sz w:val=\"", SZ,
  "\"/><w:szCs w:val=\"", SZ, "\"/><w:lang w:val=\"en-GB\"/></w:rPr></w:rPrDefault><w:pPrDefault><w:pPr>",
  "<w:spacing w:after=\"0\" w:line=\"240\" w:lineRule=\"auto\"/></w:pPr></w:pPrDefault></w:docDefaults>",
  "<w:style w:type=\"paragraph\" w:default=\"1\" w:styleId=\"Normal\"><w:name w:val=\"Normal\"/><w:qFormat/></w:style></w:styles>")
content_types <- paste0("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
  "<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\">",
  "<Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/>",
  "<Default Extension=\"xml\" ContentType=\"application/xml\"/>",
  "<Override PartName=\"/word/document.xml\" ContentType=\"application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml\"/>",
  "<Override PartName=\"/word/styles.xml\" ContentType=\"application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml\"/></Types>")
rels <- paste0("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
  "<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">",
  "<Relationship Id=\"rId1\" Type=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument\" Target=\"word/document.xml\"/></Relationships>")
doc_rels <- paste0("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
  "<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">",
  "<Relationship Id=\"rId1\" Type=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles\" Target=\"styles.xml\"/></Relationships>")

tmp <- file.path(tempdir(), "table1_docx"); unlink(tmp, recursive = TRUE)
dir.create(file.path(tmp, "_rels"), recursive = TRUE); dir.create(file.path(tmp, "word", "_rels"), recursive = TRUE)
wr <- function(txt, f) { con <- file(file.path(tmp, f), "wb"); writeBin(charToRaw(enc2utf8(txt)), con); close(con) }
wr(content_types, "[Content_Types].xml"); wr(rels, "_rels/.rels"); wr(document, "word/document.xml")
wr(doc_rels, "word/_rels/document.xml.rels"); wr(styles, "word/styles.xml")
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
out_abs <- file.path(normalizePath(dirname(out_file)), basename(out_file)); unlink(out_abs)
owd <- setwd(tmp)
zip(out_abs, c("[Content_Types].xml", "_rels/.rels", "word/document.xml", "word/_rels/document.xml.rels", "word/styles.xml"),
    flags = "-qX")
setwd(owd)
message("wrote ", out_file)
