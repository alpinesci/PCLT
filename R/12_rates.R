# =============================================================================
# 12_rates.R
# Rate of physiological change (annual variance weighted trajectory distance)
#  - for each sex and component, the number of breakpoints is selected by BIC (1 to
#    5) on the pooled reference and fixed across replicates; segmented fits of PC1
#    and PC2 on age give fitted trajectories; the annual rate is the variance
#    weighted distance between consecutive fitted ages
#  - stage summary: median of the annual rates within each life stage (primary analysis)
#    and root mean square (secondary analysis;
#    reported in the Supplementary Information)
#  - uncertainty: N_BOOT (1,000) participant level replicates (seed 1000 + b), the same
#    replicates for the curve bands, the median ratios and the root mean square ratios
#  - robustness: unweighted cell means; unbiased split half rates (50 splits, seed 11)
# Output: output/results/rates.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
A <- load_der("analysis"); D <- A$D; X <- as.matrix(D[, CORE]); E1 <- load_res("e1")
ref1 <- E1$p$rotation[, 1]; ref2 <- E1$p$rotation[, 2]

# starting values: BIC selected breakpoints on the pooled reference (rounded to 0.1 year)
st0 <- list(); for (s in c("Female", "Male")) { st0[[s]] <- list(); for (pc in c("PC1", "PC2")) {
  d <- E1$C[E1$C$sex == s, ]; d$y <- d[[pc]]; l <- lm(y ~ age, d)
  b <- seg_bic(l, 1:5)
  st0[[s]][[pc]] <- round(seg_psi(seg_best(l, which.min(b)), which.min(b)), 1) } }

cells <- function(idx, weighted = TRUE) {
  d <- D[idx, ]; x <- X[idx, ]; w0 <- if (weighted) d$WTMEC2YR else rep(1, nrow(d))
  x <- std_within(x, d$cycle, w0)
  g <- paste(d$sex, d$age); r <- rowsum(x * w0, g) / as.vector(rowsum(w0, g)); k <- do.call(rbind, strsplit(rownames(r), " "))
  p <- prcomp(r, scale. = TRUE); ve <- p$sdev^2 / sum(p$sdev^2)
  data.frame(sex = k[, 1], age = as.numeric(k[, 2]), PC1 = p$x[, 1] * sign(sum(p$rotation[, 1] * ref1)),
             PC2 = p$x[, 2] * sign(sum(p$rotation[, 2] * ref2)), ve1 = ve[1], ve2 = ve[2])
}
annual <- function(C) {   # annual rates, females (ages 13 to 79) then males
  unlist(lapply(c("Female", "Male"), function(s) { d <- C[C$sex == s, ]; d <- d[order(d$age), ]; fit <- list()
    for (pc in c("PC1", "PC2")) { d$y <- d[[pc]]; l <- lm(y ~ age, d)
      f <- seg_best(l, length(st0[[s]][[pc]]), st0[[s]][[pc]])
      fit[[pc]] <- if (is.null(f)) fitted(l) else fitted(f) }
    sqrt(d$ve1[1] * diff(fit$PC1)^2 + d$ve2[1] * diff(fit$PC2)^2) }))
}
AGE <- rep(13:79, 2); SEX <- rep(c("Female", "Male"), each = 67); STG <- cut(AGE, STAGE_BOUNDS, labels = STAGES)
stage_sum <- function(v, f) sapply(c("Female", "Male"), function(s) tapply(v[SEX == s], STG[SEX == s], f))
ratios <- function(S) c("Males: Early Adolescence vs Sexual Divergence" = S[1, 2] / S[2, 2], "Females: Early Adolescence vs Sexual Divergence" = S[1, 1] / S[2, 1],
  "Females: Sexual Convergence vs Sexual Divergence" = S[3, 1] / S[2, 1], "Sexual Convergence: females vs males" = S[3, 1] / S[3, 2],
  "Females: Late Adulthood vs Sexual Divergence" = S[4, 1] / S[2, 1], "Males: Late Adulthood vs Sexual Divergence" = S[4, 2] / S[2, 2])
rms <- function(x) sqrt(mean(x^2))
strata <- split(seq_len(nrow(D)), paste(D$cycle, D$sex, D$age))
resample <- function(seed) { set.seed(seed); unlist(lapply(strata, function(s) s[sample.int(length(s), length(s), TRUE)]), use.names = FALSE) }

pt <- annual(cells(seq_len(nrow(D))))
msg("Bootstrap (", N_BOOT, "replicates): annual rate curves, median and root mean square stage ratios")
chunk_dir <- file.path(DIR$results, "chunks_rates"); dir.create(chunk_dir, showWarnings = FALSE)
MAXC <- as.integer(Sys.getenv("PCLT_MAX_CHUNKS", unset = "0")); NEWC <- 0
for (s0 in seq(1, N_BOOT, by = 100)) { fn <- file.path(chunk_dir, sprintf("rates_%04d.rds", s0)); if (file.exists(fn)) next
  if (MAXC > 0 && NEWC >= MAXC) { msg("Chunk limit reached; rerun to continue"); quit(save = "no", status = 3) }; NEWC <- NEWC + 1
  msg("replicates", s0, "to", min(s0 + 99, N_BOOT)); saveRDS(t(sapply(s0:min(s0 + 99, N_BOOT), function(b) annual(cells(resample(1000 + b))))), fn) }
Ball <- do.call(rbind, lapply(list.files(chunk_dir, "^rates_", full.names = TRUE), readRDS))[seq_len(N_BOOT), ]
Brms <- t(apply(Ball, 1, function(v) ratios(stage_sum(v, rms)))); Rm <- t(apply(Ball, 1, function(v) ratios(stage_sum(v, median))))
dev <- sweep(Ball, 2, apply(Ball, 2, median, na.rm = TRUE)); band <- apply(dev, 2, quantile, c(.025, .975), na.rm = TRUE)
summ <- function(p0, B) data.frame(ratio = names(p0), est = p0, lo = apply(B, 2, quantile, .025, na.rm = TRUE), hi = apply(B, 2, quantile, .975, na.rm = TRUE), row.names = NULL)
unw <- annual(cells(seq_len(nrow(D)), weighted = FALSE))

# unbiased split half rates in the reference PCA (squared annual step = product of steps of two random halves)
Zs <- A$Z; p <- E1$p; ve <- E1$ve; ci <- split(seq_len(nrow(D)), factor(paste(D$sex, D$age)))
cm <- function(idx) { g <- factor(paste(D$sex, D$age)[idx], levels = names(ci)); M <- rowsum(Zs[idx, ] * D$w[idx], g, reorder = TRUE) / as.vector(rowsum(D$w[idx], g, reorder = TRUE))
  P <- scale(M, p$center, p$scale) %*% p$rotation[, 1:2]; k <- do.call(rbind, strsplit(rownames(M), " ")); data.frame(sex = k[, 1], age = as.numeric(k[, 2]), PC1 = P[, 1], PC2 = P[, 2]) }
set.seed(11)
SH <- do.call(rbind, lapply(1:50, function(i) { h <- lapply(ci, function(j) { j <- sample(j); n <- length(j); list(j[seq_len(n %/% 2)], j[(n %/% 2 + 1):n]) })
  a <- cm(unlist(lapply(h, `[[`, 1))); b <- cm(unlist(lapply(h, `[[`, 2)))
  do.call(rbind, lapply(c("Female", "Male"), function(s) { x <- a[a$sex == s, ]; x <- x[order(x$age), ]; y <- b[b$sex == s, ]; y <- y[order(y$age), ]
    data.frame(sex = s, age = x$age[-1], d2u = ve[1] * diff(x$PC1) * diff(y$PC1) + ve[2] * diff(x$PC2) * diff(y$PC2)) })) }))
SH <- SH %>% group_by(sex, age) %>% summarise(d2u = mean(d2u)) %>% mutate(stage = cut(age, STAGE_BOUNDS, labels = STAGES)) %>%
  group_by(sex, stage) %>% summarise(mean_d2u = mean(d2u), rate = ifelse(mean(d2u) > 0, sqrt(mean(d2u)), NA))

save_res(list(start = st0, curve = data.frame(sex = SEX, age = AGE, rate = pt, lo = pmax(pt + band[1, ], 0), hi = pt + band[2, ]),
              median_ratios = summ(ratios(stage_sum(pt, median)), Rm), rms_ratios = summ(ratios(stage_sum(pt, rms)), Brms),
              unweighted_median = ratios(stage_sum(unw, median)), unweighted_rms = ratios(stage_sum(unw, rms)), split_half = SH), "rates")
msg("Median ratios:", paste(round(ratios(stage_sum(pt, median)), 2), collapse = ", "), "| RMS:", paste(round(ratios(stage_sum(pt, rms)), 2), collapse = ", "))
