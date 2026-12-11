# =============================================================================
# 13_drivers.R
# Biomarker drivers at the life stage boundaries (core panel, pooled data).
# For each sex and boundary (integer last ages of the earlier stage: 17, 44, 54),
# the change in each biomarker between the five single year cells after the
# boundary and the five ending at it, in weighted cell means of the within cycle
# standardised values, divided by the biomarker SD. 300 bootstrap replicates
# within age and sex cells (seed 5); a driver's interval excludes 0.
# Output: output/results/drivers.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
A <- load_der("analysis"); D <- A$D; Z <- A$Z
cell <- paste(D$sex, D$age); cells <- sort(unique(cell)); ck <- do.call(rbind, strsplit(cells, " ")); csex <- ck[, 1]; cage <- as.numeric(ck[, 2])
wmean <- function(idx) { g <- factor(cell[idx], levels = cells); rowsum(Z[idx, ] * D$w[idx], g, reorder = TRUE) / as.vector(rowsum(D$w[idx], g, reorder = TRUE)) }
sdv <- apply(Z, 2, sd)
chg <- function(M) { out <- list(); for (s in c("Female", "Male")) for (b in c(17, 44, 54)) {
  a <- csex == s & cage %in% (b + 1):(b + 5); z <- csex == s & cage %in% (b - 4):b
  out[[paste(s, b)]] <- (colMeans(M[a, , drop = FALSE]) - colMeans(M[z, , drop = FALSE])) / sdv }; do.call(rbind, out) }
obs <- chg(wmean(seq_len(nrow(D)))); byc <- split(seq_len(nrow(D)), factor(cell, levels = cells)); set.seed(5)
bt <- replicate(300, chg(wmean(unlist(lapply(byc, function(i) i[sample.int(length(i), replace = TRUE)])))))
save_res(list(obs = obs, lo = apply(bt, 1:2, quantile, .025), hi = apply(bt, 1:2, quantile, .975)), "drivers")
msg("Drivers saved")
