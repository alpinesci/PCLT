# =============================================================================
# 11_boundaries.R
# Bootstrap of the life stage boundaries on the pooled data.
#  - participant bootstrap: N_BOOT replicates, resampling within age, sex and cycle
#    cells (seed 1000 + replicate)
#  - design based bootstrap: N_BOOT / 2 replicates, resampling primary sampling
#    units within strata within cycle (seed 5000 + replicate)
#  - each replicate repeats the full pipeline (within cycle standardisation,
#    weighted cell means, PCA with signs aligned to the reference, male and female
#    distance, segmented regression): number of boundaries selected by BIC (1 to 7)
#    and the 3 and 4 boundary fits
#  - unweighted sensitivity on the full data
# Replicates are saved in chunks of 50 so that an interrupted run resumes.
# Output: output/results/boundaries.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
A <- load_der("analysis"); D <- A$D; X <- as.matrix(D[, CORE]); E1 <- load_res("e1")
ref1 <- E1$p$rotation[, 1]; ref2 <- E1$p$rotation[, 2]
chunk_dir <- file.path(DIR$results, "chunks_boundaries"); dir.create(chunk_dir, showWarnings = FALSE)

pipeline <- function(idx, weighted = TRUE) {
  d <- D[idx, ]; x <- X[idx, ]; w0 <- if (weighted) d$WTMEC2YR else rep(1, nrow(d))
  x <- std_within(x, d$cycle, w0)
  g <- paste(d$sex, d$age); r <- rowsum(x * w0, g) / as.vector(rowsum(w0, g))
  k <- do.call(rbind, strsplit(rownames(r), " ")); sx <- k[, 1]; ag <- as.numeric(k[, 2])
  p <- prcomp(r, scale. = TRUE); ve <- p$sdev^2 / sum(p$sdev^2)
  pc1 <- p$x[, 1] * sign(sum(p$rotation[, 1] * ref1)); pc2 <- p$x[, 2] * sign(sum(p$rotation[, 2] * ref2))
  mi <- which(sx == "Male"); fi <- which(sx == "Female"); mi <- mi[order(ag[mi])]; fi <- fi[order(ag[fi])]
  dd <- data.frame(age = ag[mi], d = sqrt(ve[1] * (pc1[mi] - pc1[fi])^2 + ve[2] * (pc2[mi] - pc2[fi])^2))
  base <- lm(d ~ age, dd)
  bic <- seg_bic(base, 1:7)
  b3 <- seg_psi(seg_best(base, 3, c(17.7, 44.3, 54.6)), 3)
  b4 <- seg_psi(seg_best(base, 4, c(17.7, 44.3, 55.2, 73)), 4)
  c(kbest = if (all(is.na(bic))) NA else which.min(bic), b3 = b3, b4 = b4)
}
strata <- split(seq_len(nrow(D)), paste(D$cycle, D$sex, D$age))
psu <- split(seq_len(nrow(D)), paste(D$cycle, D$SDMVSTRA, D$SDMVPSU)); st <- tapply(names(psu), sub(" [^ ]+$", "", names(psu)), identity)
pboot <- function(b) { set.seed(1000 + b); pipeline(unlist(lapply(strata, function(s) s[sample.int(length(s), length(s), TRUE)]), use.names = FALSE)) }
cboot <- function(b) { set.seed(5000 + b); ids <- unlist(lapply(st, function(u) sample(u, length(u), TRUE)), use.names = FALSE); pipeline(unlist(psu[ids], use.names = FALSE)) }
MAXC <- as.integer(Sys.getenv("PCLT_MAX_CHUNKS", unset = "0")); NEWC <- 0   # optional: stop after this many new chunks (0 = no limit)
run_chunks <- function(f, n, tag) {
  for (s in seq(1, n, by = 50)) { fn <- file.path(chunk_dir, sprintf("%s_%04d.rds", tag, s)); if (file.exists(fn)) next
    if (MAXC > 0 && NEWC >= MAXC) { msg("Chunk limit reached; rerun to continue"); quit(save = "no", status = 3) }; NEWC <<- NEWC + 1
    msg(tag, "replicates", s, "to", min(s + 49, n)); saveRDS(do.call(rbind, lapply(s:min(s + 49, n), function(b) suppressWarnings(f(b)))), fn) }
  do.call(rbind, lapply(list.files(chunk_dir, paste0("^", tag, "_"), full.names = TRUE), readRDS))[seq_len(n), ]
}
full <- suppressWarnings(pipeline(seq_len(nrow(D)))); unw <- suppressWarnings(pipeline(seq_len(nrow(D)), weighted = FALSE))
Pb <- run_chunks(pboot, N_BOOT, "participant"); Cb <- run_chunks(cboot, N_BOOT %/% 2, "design")
save_res(list(full = full, unweighted = unw, participant = Pb, design = Cb), "boundaries")
msg("BIC selects 3 boundaries in", round(100 * mean(Pb[, "kbest"] == 3, na.rm = TRUE), 1), "% (participant) and",
    round(100 * mean(Cb[, "kbest"] == 3, na.rm = TRUE), 1), "% (design based) of replicates")
