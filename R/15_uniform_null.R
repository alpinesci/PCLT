# =============================================================================
# 15_uniform_null.R
# Secondary analysis: robustness of the life stage
# boundaries to age sampling density and to chance, prompted by preprints critical of
# lifespan "waves" analyses (Carbonneau et al., bioRxiv 2026).
#  1. Uniform age check: 200 subsamples (seed 7000 + b) with the same number of
#     participants in every sex and single year of age cell (the smallest cell, 172),
#     allocated across cycles as evenly as availability allows, drawn without
#     replacement; pipeline of module 11 with and without survey weights.
#  2. Null check: 200 permutations (seed 8000 + b), age shuffled within sex and cycle
#     at participant level before the pipeline (weighted).
# The pipeline is that of module 11 (BIC over 1 to 7 breakpoints, seg_best fits);
# additional outputs: the male and female distance curve, and the BIC of a straight line
# (0 breakpoints), reported as a descriptor because the specified BIC comparison does not
# include 0 breakpoints.
# Replicates are run on two cores and saved in chunks of 20 (resumable).
# Output: output/results/uniform_null.rds (aggregated; no participant level rows)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
library(parallel)
A <- load_der("analysis"); D <- A$D; X <- as.matrix(D[, CORE]); E1 <- load_res("e1")
ref1 <- E1$p$rotation[, 1]; ref2 <- E1$p$rotation[, 2]
N_REP <- 200; CHUNK <- 20; CORES <- max(1, min(2, detectCores()))
chunk_dir <- file.path(DIR$results, "chunks_uniform_null"); dir.create(chunk_dir, showWarnings = FALSE)

# module 11 pipeline, with an optional replacement age vector and extra outputs
pipeline <- function(idx, weighted = TRUE, age = NULL) {
  d <- D[idx, ]; if (!is.null(age)) d$age <- age; x <- X[idx, ]; w0 <- if (weighted) d$WTMEC2YR else rep(1, nrow(d))
  x <- std_within(x, d$cycle, w0)
  g <- paste(d$sex, d$age); r <- rowsum(x * w0, g) / as.vector(rowsum(w0, g))
  k <- do.call(rbind, strsplit(rownames(r), " ")); sx <- k[, 1]; ag <- as.numeric(k[, 2])
  p <- prcomp(r, scale. = TRUE); ve <- p$sdev^2 / sum(p$sdev^2)
  pc1 <- p$x[, 1] * sign(sum(p$rotation[, 1] * ref1)); pc2 <- p$x[, 2] * sign(sum(p$rotation[, 2] * ref2))
  mi <- which(sx == "Male"); fi <- which(sx == "Female"); mi <- mi[order(ag[mi])]; fi <- fi[order(ag[fi])]
  dd <- data.frame(age = ag[mi], d = sqrt(ve[1] * (pc1[mi] - pc1[fi])^2 + ve[2] * (pc2[mi] - pc2[fi])^2))
  base <- lm(d ~ age, dd)
  bic <- seg_bic(base, 1:7); bic0 <- BIC(base)
  b3 <- seg_psi(seg_best(base, 3, c(17.7, 44.3, 54.6)), 3)
  list(kbest = if (all(is.na(bic))) NA else which.min(bic), kbest0 = if (all(is.na(bic))) 0 else c(0, 1:7)[which.min(c(bic0, bic))],
       bic = c(bic0, bic), b3 = b3, ve = ve[1:2], dist = setNames(dd$d, dd$age))
}

# 1. uniform subsamples: per cell allocation across cycles, as even as availability allows
cells <- split(seq_len(nrow(D)), paste(D$sex, D$age)); n_min <- min(lengths(cells))
alloc <- function(a, n) { al <- setNames(rep(0, length(a)), names(a)); rem <- n
  while (rem > 0) { open <- names(sort(a[al < a], decreasing = TRUE)); share <- max(1, floor(rem / length(open)))
    for (j in open) { add <- min(share, a[[j]] - al[[j]], rem); al[[j]] <- al[[j]] + add; rem <- rem - add; if (rem == 0) break } }
  al }
plan_u <- lapply(cells, function(i) { byc <- split(i, D$cycle[i]); list(byc = byc, n = alloc(lengths(byc), n_min)) })
invariant(all(sapply(plan_u, function(p) sum(p$n)) == n_min), "every cell allocated exactly the smallest cell size")
balance <- t(sapply(plan_u, function(p) c(min_per_cycle = min(p$n), max_per_cycle = max(p$n), cycles = length(p$n))))
uni_idx <- function(b) { set.seed(7000 + b); unlist(lapply(plan_u, function(p) unlist(lapply(names(p$byc), function(cy) { v <- p$byc[[cy]]; v[sample.int(length(v), p$n[[cy]])] }), use.names = FALSE)), use.names = FALSE) }
# 2. null: age shuffled within sex and cycle
grp <- split(seq_len(nrow(D)), paste(D$sex, D$cycle))
null_age <- function(b) { set.seed(8000 + b); a <- D$age; for (i in grp) a[i] <- if (length(i) > 1) sample(a[i]) else a[i]; a }

one <- function(tag, b) suppressWarnings(switch(tag,
  uniform = { i <- uni_idx(b); list(w = pipeline(i, TRUE), u = pipeline(i, FALSE)) },
  null = list(w = pipeline(seq_len(nrow(D)), TRUE, age = null_age(b)))))
MAXC <- as.integer(Sys.getenv("PCLT_MAX_CHUNKS", unset = "0")); NEWC <- 0
run_chunks <- function(tag) {
  for (s in seq(1, N_REP, by = CHUNK)) { fn <- file.path(chunk_dir, sprintf("%s_%04d.rds", tag, s)); if (file.exists(fn)) next
    if (MAXC > 0 && NEWC >= MAXC) { msg("Chunk limit reached; rerun to continue"); quit(save = "no", status = 3) }; NEWC <<- NEWC + 1
    msg(tag, "replicates", s, "to", s + CHUNK - 1); saveRDS(mclapply(s:(s + CHUNK - 1), function(b) one(tag, b), mc.cores = CORES, mc.set.seed = FALSE), fn) }
  unlist(lapply(list.files(chunk_dir, paste0("^", tag, "_"), full.names = TRUE), readRDS), recursive = FALSE)[seq_len(N_REP)]
}
U <- run_chunks("uniform"); N <- run_chunks("null")
invariant(!any(sapply(c(U, N), function(x) inherits(x, "try-error") || is.null(x))), "all replicates completed")

summ <- function(L) { kb <- sapply(L, `[[`, "kbest"); k0 <- sapply(L, `[[`, "kbest0"); B3 <- t(sapply(L, `[[`, "b3")); Dm <- t(sapply(L, `[[`, "dist"))
  list(kbest = kb, kbest0 = k0, share3 = mean(kb == 3, na.rm = TRUE), share3_with0 = mean(k0 == 3, na.rm = TRUE), table_k = table(factor(kb, 1:7)), table_k0 = table(factor(k0, 0:7)),
       b3 = B3, b3_summary = apply(B3, 2, quantile, c(.025, .5, .975), na.rm = TRUE), dist = Dm, dist_range = apply(Dm, 1, function(z) max(z) - min(z)),
       dist_mean = rowMeans(Dm), bic = t(sapply(L, `[[`, "bic"))) }
full <- suppressWarnings(pipeline(seq_len(nrow(D)), TRUE))
res <- list(n_min = n_min, smallest_cell = names(cells)[which.min(lengths(cells))], n_subsample = n_min * length(cells), balance = balance,
  uniform_weighted = summ(lapply(U, `[[`, "w")), uniform_unweighted = summ(lapply(U, `[[`, "u")), null = summ(lapply(N, `[[`, "w")),
  full = list(kbest = full$kbest, kbest0 = full$kbest0, bic = full$bic, b3 = full$b3, dist_range = max(full$dist) - min(full$dist), dist = full$dist))
invariant(isTRUE(all.equal(unname(round(res$full$b3, 1)), c(17.7, 44.3, 54.6))), "full data pipeline reproduces the primary boundaries")
# scale free descriptors of the distance curves (PCA units differ between the null and the data, because
# standardisation inflates noise when biomarkers carry no age signal): lag 1 autocorrelation across ages
# and range relative to the mean level; plus the 4 breakpoint fit on the saved curves where BIC selected four
ac1 <- function(z) cor(z[-1], z[-length(z)])
for (s in c("uniform_weighted", "uniform_unweighted", "null")) { Dm <- res[[s]]$dist
  res[[s]]$dist_ac1 <- apply(Dm, 1, ac1); res[[s]]$dist_rel_range <- res[[s]]$dist_range / res[[s]]$dist_mean
  i4 <- which(res[[s]]$kbest == 4); ages <- as.numeric(colnames(Dm))
  res[[s]]$b4_when_selected <- if (length(i4)) t(sapply(i4, function(i) seg_psi(seg_best(lm(d ~ age, data.frame(age = ages, d = Dm[i, ])), 4, c(17.7, 44.3, 55.2, 73)), 4))) else NULL }
res$full$dist_ac1 <- ac1(res$full$dist); res$full$dist_rel_range <- res$full$dist_range / mean(res$full$dist)
save_res(res, "uniform_null")
f <- function(s) paste(sprintf("%.1f (%.1f to %.1f)", s[2, ], s[1, ], s[3, ]), collapse = "; ")
msg(sprintf("Uniform (n %d per cell): three selected %.1f%% weighted, %.1f%% unweighted | weighted %s", n_min, 100 * res$uniform_weighted$share3, 100 * res$uniform_unweighted$share3, f(res$uniform_weighted$b3_summary)))
msg(sprintf("Null: three selected %.1f%% | k table %s", 100 * res$null$share3, paste(names(res$null$table_k), res$null$table_k, collapse = " ")))
