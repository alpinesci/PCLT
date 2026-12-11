# =============================================================================
# 00_setup.R
# Paths, packages, constants and small helpers used by every module.
# All paths are relative to the repository root. Run from the repository root,
# or set the environment variable PCLT_ROOT to it.
# =============================================================================
ROOT <- Sys.getenv("PCLT_ROOT", unset = getwd())
P <- function(...) file.path(ROOT, ...)
DIR <- list(
  nhanes    = P("data", "nhanes"),      # one folder per cycle, e.g. data/nhanes/1999-2000/*.xpt
  mortality = P("data", "mortality"),   # NHANES_<cycle>_MORT_2019_PUBLIC.dat
  dnam      = P("data", "dnam"),        # dnmepi.sas7bdat (or DNMEPI.xpt)
  knhanes   = P("data", "knhanes"),     # KNHANES SAS files (registration required)
  derived   = P("output", "derived"),   # harmonised analysis datasets
  results   = P("output", "results"),   # saved result objects; figures and tables read only these
  figures   = P("output", "figures"),
  tables    = P("output", "tables"))
for (d in DIR[c("derived", "results", "figures", "tables")]) dir.create(d, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(tidyr); library(splines); library(survey); library(survival)
  library(segmented); library(vegan)
})
options(survey.lonely.psu = "adjust", dplyr.summarise.inform = FALSE)

CYCLES <- c("1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008",
            "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018")
HALF_A <- CYCLES[c(1, 3, 5, 7, 9)]               # exposure screen: discovery cycles (alternating split)
EARLY  <- CYCLES[1:5]                            # exposure screen: temporal split, first half
STAGE_BOUNDS <- c(11, 17.7, 44.1, 54.7, 79)      # integer age assignment identical to 17.7, 44.3, 54.6
STAGES <- c("Early Adolescence", "Sexual Divergence", "Sexual Convergence", "Late Adulthood")
SEED <- 20261023
N_BOOT <- as.integer(Sys.getenv("PCLT_NBOOT", unset = "1000"))   # set lower for a quick test run

# 40 analyte core panel (names as in 2003 to 2018; aliases for 1999 to 2002 harmonised in 02_core_panel.R)
CORE <- c("LBDSALSI","LBXSAPSI","LBXSASSI","LBXSATSI","LBXSC3SI","LBDSBUSI","LBDSCASI","LBDSCHSI","LBXSCLSI","LBDSCRSI",
          "LBXSGTSI","LBDSGBSI","LBDSGLSI","LBDSIRSI","LBXSKSI","LBXSLDSI","LBXSNASI","LBXSOSSI","LBDSPHSI","LBDSTBSI",
          "LBDSTPSI","LBDSTRSI","LBDSUASI","LBXWBCSI","LBDLYMNO","LBDMONO","LBDNENO","LBDEONO","LBDBANO","LBXRBCSI",
          "LBXHGB","LBXHCT","LBXMCVSI","LBXMCHSI","LBXMC","LBXRDW","LBXPLTSI","LBXMPSI","LBXGH","LBDHDDSI")
ALIAS <- list(LBXSAPSI = "LBDSAPSI", LBXSLDSI = "LBDSLDSI", LBDHDDSI = "LBDHDLSI")
CORE_NAMES <- c(LBDSALSI="Albumin", LBXSAPSI="Alkaline phosphatase", LBXSASSI="AST", LBXSATSI="ALT", LBXSC3SI="Bicarbonate",
  LBDSBUSI="Urea", LBDSCASI="Calcium", LBDSCHSI="Cholesterol", LBXSCLSI="Chloride", LBDSCRSI="Creatinine", LBXSGTSI="GGT",
  LBDSGBSI="Globulin", LBDSGLSI="Glucose", LBDSIRSI="Iron", LBXSKSI="Potassium", LBXSLDSI="LDH", LBXSNASI="Sodium",
  LBXSOSSI="Osmolality", LBDSPHSI="Phosphorus", LBDSTBSI="Bilirubin", LBDSTPSI="Total protein", LBDSTRSI="Triglycerides",
  LBDSUASI="Uric acid", LBXWBCSI="White cells", LBDLYMNO="Lymphocytes", LBDMONO="Monocytes", LBDNENO="Neutrophils",
  LBDEONO="Eosinophils", LBDBANO="Basophils", LBXRBCSI="Red cells", LBXHGB="Haemoglobin", LBXHCT="Haematocrit",
  LBXMCVSI="MCV", LBXMCHSI="MCH", LBXMC="MCHC", LBXRDW="RDW", LBXPLTSI="Platelets", LBXMPSI="MPV", LBXGH="HbA1c",
  LBDHDDSI="HDL cholesterol")

# ---- helpers -----------------------------------------------------------------
# List the .xpt files of one cycle.
nh_files <- function(cycle) list.files(file.path(DIR$nhanes, cycle), pattern = "\\.xpt$", ignore.case = TRUE, full.names = TRUE)
# Read one NHANES file of a cycle by its base name (for example "DEMO", "BIOPRO"); NULL if absent.
read_nh <- function(cycle, base) {
  f <- grep(paste0("/", base, "(_[A-J])?\\.xpt$"), nh_files(cycle), ignore.case = TRUE, value = TRUE)
  if (!length(f)) return(NULL)
  as.data.frame(zap_labels(read_xpt(f[1])))
}
# Weighted standardisation of the columns of X within each level of g (within cycle standardisation).
std_within <- function(X, g, w) {
  for (k in unique(g)) {
    i <- g == k; m <- colSums(X[i, , drop = FALSE] * w[i]) / sum(w[i])
    s <- sqrt(colSums(sweep(X[i, , drop = FALSE], 2, m)^2 * w[i]) / sum(w[i]))
    X[i, ] <- sweep(sweep(X[i, , drop = FALSE], 2, m), 2, s, "/")
  }
  X
}
save_res <- function(obj, name) saveRDS(obj, file.path(DIR$results, paste0(name, ".rds")))
load_res <- function(name) readRDS(file.path(DIR$results, paste0(name, ".rds")))
save_der <- function(obj, name) saveRDS(obj, file.path(DIR$derived, paste0(name, ".rds")))
load_der <- function(name) readRDS(file.path(DIR$derived, paste0(name, ".rds")))
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

# Extract one variable from whichever file(s) of each cycle contain it (requires 01_index.R).
# Returns SEQN, cycle, value; optionally the file's subsample weight (first WT* column other
# than the interview and examination weights; NA when the file has none) and the NHANES
# limit of detection flag (LC variable; 1 = below the limit).
.IDX <- NULL
get_var <- function(var, cycles = CYCLES, weight = FALSE, lc = FALSE) {
  if (is.null(.IDX)) .IDX <<- load_der("header_index")
  out <- list()
  for (cy in cycles) {
    cand <- unique(.IDX$path[.IDX$cycle == cy & .IDX$var == var])
    best <- NULL
    for (f in cand) {
      cols <- .IDX$var[.IDX$path == f]
      if (!"SEQN" %in% cols) next
      wcol <- grep("^WT", cols, value = TRUE); wcol <- setdiff(wcol[!grepl("4YR", wcol)], c("WTMEC2YR", "WTINT2YR"))
      lcol <- substr(paste0(substr(var, 1, 2), "D", substr(var, 4, nchar(var)), "LC"), 1, 8)
      sel <- c("SEQN", var, if (weight && length(wcol)) wcol[1], if (lc && lcol %in% cols) lcol)
      d <- as.data.frame(zap_labels(read_xpt(f, col_select = all_of(sel))))
      d <- d[!is.na(d[[var]]), , drop = FALSE]
      r <- data.frame(SEQN = d$SEQN, cycle = cy, value = d[[var]], file = basename(f))
      if (weight) r$w <- if (length(wcol)) d[[wcol[1]]] else NA_real_
      if (lc) r$below_lod <- if (lcol %in% names(d)) as.integer(d[[lcol]] >= 0.5) else NA_integer_
      if (is.null(best) || nrow(r) > nrow(best)) best <- r
    }
    out[[cy]] <- best
  }
  do.call(rbind, out)
}

# Displacement, sex axis shift and dysregulation from an arbitrary analyte matrix X for participants d
# (same pipeline as 10_trajectory.R: within cycle standardisation, weighted cell means, PCA, loess, residuals).
measures <- function(d, X, ncyc = length(unique(d$cycle))) {
  w0 <- d$WTMEC2YR; X <- std_within(X, d$cycle, w0); w <- w0 / ncyc; g <- paste(d$sex, d$age)
  M <- rowsum(X * w, g) / as.vector(rowsum(w, g)); p <- prcomp(M, scale. = TRUE); k <- do.call(rbind, strsplit(rownames(M), " "))
  C <- data.frame(sex = k[, 1], age = as.numeric(k[, 2]), PC1 = p$x[, 1], PC2 = p$x[, 2], n = as.vector(table(g)[rownames(M)]))
  s1 <- ifelse(mean(C$PC1[C$sex == "Male"]) > mean(C$PC1[C$sex == "Female"]), 1, -1); s2 <- sign(cor(C$PC2, C$age)); C$PC1 <- C$PC1 * s1; C$PC2 <- C$PC2 * s2
  sc <- scale(X, p$center, p$scale) %*% p$rotation[, 1:2]; sc[, 1] <- sc[, 1] * s1; sc[, 2] <- sc[, 2] * s2
  g1 <- g2 <- numeric(nrow(d)); for (s in c("Male", "Female")) { cs <- C[C$sex == s, ]; i <- d$sex == s
    g1[i] <- predict(loess(PC1 ~ age, cs, weights = n, span = .5), data.frame(age = d$age[i])); g2[i] <- predict(loess(PC2 ~ age, cs, weights = n, span = .5), data.frame(age = d$age[i])) }
  r2 <- sc[, 2] - g2; r1 <- (sc[, 1] - g1) * ifelse(d$sex == "Female", 1, -1)
  S <- cov.wt(X, wt = w / sum(w)); e <- eigen(S$cov, symmetric = TRUE); Si <- e$vectors %*% diag(1 / e$values, nrow = length(e$values)) %*% t(e$vectors)
  dz <- sweep(X, 2, S$center); md <- log(rowSums((dz %*% Si) * dz))
  list(disp = as.vector(r2 / sd(r2)), sexshift = as.vector(r1 / sd(r1)), dys = (md - mean(md)) / sd(md), pc1 = as.vector(sc[, 1]), load2 = p$rotation[, 2] * s2, p = p, s2 = s2)
}

# ---- invariants ----------------------------------------------------------------
# Structural checks stop the run when an invariant fails. Set PCLT_STRICT=0 to report
# failures as warnings instead (for example, when NHANES releases revised files).
STRICT <- Sys.getenv("PCLT_STRICT", unset = "1") != "0"
invariant <- function(cond, what) {
  if (isTRUE(cond)) return(invisible(TRUE))
  if (STRICT) stop("Invariant failed: ", what, call. = FALSE) else warning("Invariant failed: ", what, call. = FALSE)
}

# ---- segmented regression independent of starting values -----------------------------
# seg_best(base, k, psi): fit k breakpoints on age from (1) the given starting values,
# (2) segmented's default quantile starts and (3) 20 random starting sets (uniform within
# the age range, at least 3 years apart, fixed local seed that leaves the global random
# number stream untouched); each fit without segmented's internal bootstrap restarts;
# returns the converged fit with the highest log likelihood (NULL if none converged).
seg_best <- function(base, k, psi = NULL, n_random = 20, seed = 1) {
  dat <- base$model; base <- lm(formula(base), data = dat)   # refit locally so that segmented finds the data
  ag <- dat$age; lo <- min(ag) + 1; hi <- max(ag) - 1
  had <- exists(".Random.seed", envir = globalenv()); if (had) old <- get(".Random.seed", envir = globalenv())
  set.seed(seed); rnd <- list(); tries <- 0
  while (length(rnd) < n_random && tries < 2000) { tries <- tries + 1; s <- sort(runif(k, lo, hi)); if (k == 1 || all(diff(s) >= 3)) rnd[[length(rnd) + 1]] <- s }
  if (had) assign(".Random.seed", old, envir = globalenv()) else rm(".Random.seed", envir = globalenv())
  starts <- c(if (!is.null(psi)) list(psi), list(NULL), rnd)
  best <- NULL; bll <- -Inf
  for (st in starts) {
    f <- tryCatch(suppressWarnings(if (is.null(st)) segmented(base, seg.Z = ~age, npsi = k, control = seg.control(n.boot = 0, it.max = 50))
                                   else segmented(base, seg.Z = ~age, psi = st, control = seg.control(n.boot = 0, it.max = 50))), error = function(e) NULL)
    if (is.null(f) || is.null(f$psi) || nrow(f$psi) != k) next
    ll <- as.numeric(logLik(f)); if (is.finite(ll) && ll > bll) { best <- f; bll <- ll }
  }
  best
}
seg_psi <- function(f, k) if (is.null(f)) rep(NA, k) else sort(f$psi[, 2])
seg_bic <- function(base, ks) sapply(ks, function(k) { f <- seg_best(base, k); if (is.null(f)) NA else BIC(f) })
