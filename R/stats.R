# Cliff's delta for PCD vs control values (+1/-1 = complete separation), and its label with a true minus sign.
cliffs <- function(pcd, ctrl) mean(sign(outer(pcd, ctrl, `-`)))
fmt_d  <- function(d) sub("-", "\u2212", sprintf("%+.2f", d))
