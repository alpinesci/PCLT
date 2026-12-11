# =============================================================================
# 24_mortality_cboot.R
# Design based bootstrap of Harrell's C for the primary mortality models
# (covariates; plus displacement; plus dysregulation; plus both), consistent with
# the other C comparisons (22_clocks_blood.R): 500 replicates resampling primary
# sampling units within strata within cycle (seed = replicate number), unweighted C.
# Saved in chunks of 50; PCLT_MAX_CHUNKS stops cleanly after n new chunks.
# Output: output/results/mortality_cboot.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
A <- load_der("mortality_data"); R <- 500
cs <- function(d) sapply(c(covariates = "", displacement = "+ disp", dysregulation = "+ dys", both = "+ disp + dys"), function(f)
  coxph(as.formula(paste("Surv(t0,t1,ev) ~ anycd + bmic + smk + edu", f, "+ strata(sex, cycle)")), data = d)$concordance["concordance"])
cl <- split(seq_len(nrow(A)), A$psu); st <- tapply(names(cl), sub(" [^ ]+$", "", names(cl)), identity)
cdir <- file.path(DIR$results, "chunks_mort_cboot"); dir.create(cdir, showWarnings = FALSE)
MAXC <- as.integer(Sys.getenv("PCLT_MAX_CHUNKS", unset = "0")); NEWC <- 0
for (s0 in seq(1, R, by = 50)) { fn <- file.path(cdir, sprintf("c_%04d.rds", s0)); if (file.exists(fn)) next
  if (MAXC > 0 && NEWC >= MAXC) { msg("Chunk limit reached; rerun to continue"); quit(save = "no", status = 3) }; NEWC <- NEWC + 1; msg("C bootstrap", s0)
  saveRDS(t(sapply(s0:min(s0 + 49, R), function(b) { set.seed(b); ids <- unlist(lapply(st, function(u) sample(u, length(u), TRUE)), use.names = FALSE); cs(A[unlist(cl[ids], use.names = FALSE), ]) })), fn) }
B <- do.call(rbind, lapply(list.files(cdir, "^c_", full.names = TRUE), readRDS))[seq_len(R), ]; colnames(B) <- c("covariates", "displacement", "dysregulation", "both")
p <- cs(A); names(p) <- colnames(B)
ci <- data.frame(model = names(p), est = p, lo = apply(B, 2, quantile, .025), hi = apply(B, 2, quantile, .975))
dif <- function(a, b) c(est = p[[a]] - p[[b]], lo = unname(quantile(B[, a] - B[, b], .025)), hi = unname(quantile(B[, a] - B[, b], .975)))
diffs <- rbind(displacement_vs_covariates = dif("displacement", "covariates"), dysregulation_vs_covariates = dif("dysregulation", "covariates"),
               dysregulation_vs_displacement = dif("dysregulation", "displacement"), both_vs_dysregulation = dif("both", "dysregulation"))
save_res(list(point = p, boot = B, intervals = ci, differences = diffs), "mortality_cboot")
msg("C:", paste(sprintf("%.3f", p), collapse = ", "))
