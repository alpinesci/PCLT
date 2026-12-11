# =============================================================================
# 14_distance_band.R
# Bootstrap band for the fitted male and female distance (Figure 2a): 200
# participant level replicates within age, sex and cycle cells (seed 2000 + b);
# each replicate repeats the pipeline and the 3 boundary segmented fit; the band is
# the 2.5th and 97.5th percentiles of the replicate deviations from their median,
# centred on the point estimate (replicate curves are slightly biased because the
# PCA is refitted in each replicate). Separate seeds keep modules 11 and 12 unchanged.
# Output: output/results/distance_band.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
A <- load_der("analysis"); D <- A$D; X <- as.matrix(D[, CORE]); E1 <- load_res("e1"); ref1 <- E1$p$rotation[, 1]; ref2 <- E1$p$rotation[, 2]
curve <- function(idx) { d <- D[idx, ]; x <- std_within(X[idx, ], d$cycle, d$WTMEC2YR); g <- paste(d$sex, d$age)
  r <- rowsum(x * d$WTMEC2YR, g) / as.vector(rowsum(d$WTMEC2YR, g)); k <- do.call(rbind, strsplit(rownames(r), " ")); sx <- k[, 1]; ag <- as.numeric(k[, 2])
  p <- prcomp(r, scale. = TRUE); ve <- p$sdev^2 / sum(p$sdev^2); pc1 <- p$x[, 1] * sign(sum(p$rotation[, 1] * ref1)); pc2 <- p$x[, 2] * sign(sum(p$rotation[, 2] * ref2))
  mi <- which(sx == "Male"); fi <- which(sx == "Female"); mi <- mi[order(ag[mi])]; fi <- fi[order(ag[fi])]
  dd <- data.frame(age = ag[mi], d = sqrt(ve[1] * (pc1[mi] - pc1[fi])^2 + ve[2] * (pc2[mi] - pc2[fi])^2))
  s <- seg_best(lm(d ~ age, dd), 3, c(17.7, 44.3, 54.6))
  if (is.null(s)) rep(NA, 68) else predict(s, data.frame(age = 12:79)) }
strata <- split(seq_len(nrow(D)), paste(D$cycle, D$sex, D$age))
cdir <- file.path(DIR$results, "chunks_distance"); dir.create(cdir, showWarnings = FALSE)
MAXC <- as.integer(Sys.getenv("PCLT_MAX_CHUNKS", unset = "0")); NEWC <- 0
for (s0 in seq(1, 200, by = 50)) { fn <- file.path(cdir, sprintf("d_%04d.rds", s0)); if (file.exists(fn)) next
  if (MAXC > 0 && NEWC >= MAXC) { msg("Chunk limit reached; rerun to continue"); quit(save = "no", status = 3) }; NEWC <- NEWC + 1; msg("replicates", s0)
  saveRDS(t(sapply(s0:(s0 + 49), function(b) { set.seed(2000 + b); curve(unlist(lapply(strata, function(s) s[sample.int(length(s), length(s), TRUE)]), use.names = FALSE)) })), fn) }
B <- do.call(rbind, lapply(list.files(cdir, "^d_", full.names = TRUE), readRDS))
dev <- sweep(B, 2, apply(B, 2, median, na.rm = TRUE)); q <- apply(dev, 2, quantile, c(.025, .975), na.rm = TRUE)
save_res(data.frame(age = 12:79, fit = E1$fit3, lo = E1$fit3 + q[1, ], hi = E1$fit3 + q[2, ]), "distance_band")
msg("Distance band saved")
