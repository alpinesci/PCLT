# =============================================================================
# 31_screen_followup.R
# Primary analysis: follow up of every relevant replicated association (pooled model):
#  1. leave one biomarker out (40 refits; robust if all keep direction and an
#     interval excluding 0)
#  2. cluster removal (displacement: glycaemic and renal; red cell, protein and
#     inflammation; dysregulation: alcohol sensitive markers); carried by a cluster
#     if removal halves the estimate or its interval includes 0
#  3. life stage interaction (Wald test; stage specific estimates)
#  4. Tier 2: adjustment for log cotinine and current smoking
#  5. scale by life stage: SD of displacement and dysregulation within stage by sex,
#     and stage specific estimates with outcomes standardised within stage, for the
#     Tier 1 associations with a significant stage interaction
# Each association is saved separately so that an interrupted run resumes.
# Output: output/results/screen_followup.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
D <- load_der("screen_data"); L <- load_der("tier2_long"); ALT <- load_der("alt_outcomes"); SC <- load_res("screen")$summary
REL <- SC %>% filter(family == "screen", repl, label == "Relevant") %>% dplyr::select(tier, exposure, outcome, est_pooled)
D$stage <- cut(D$age, STAGE_BOUNDS, labels = c("EA", "SD", "SC", "LA"))
D$lcot <- log(pmax(D$LBXCOT, 0.011)); D$smk_adj <- factor(ifelse(is.na(D$t1_smoke_current), "na", D$t1_smoke_current))
t2data <- function(x) { s <- L[L$var == x, ]; d <- D %>% inner_join(s %>% dplyr::select(SEQN, value, w), by = "SEQN"); d$w[is.na(d$w)] <- d$WTMEC2YR[is.na(d$w)]
  d <- d[d$value > 0, ]; d[[x]] <- NA
  for (cy in unique(d$cycle)) { i <- d$cycle == cy; lv <- log(d$value[i]); ww <- d$w[i]; m <- sum(lv * ww) / sum(ww); d[[x]][i] <- (lv - m) / sqrt(sum((lv - m)^2 * ww) / sum(ww)) }
  d }
fitx <- function(d, x, y, wv, ur, extra = "", inter = FALSE) {
  d <- d[!is.na(d[[x]]) & !is.na(d[[y]]) & !is.na(d[[wv]]) & d[[wv]] > 0, ]; if (ur) d <- d[is.finite(d$lucr), ]; if (extra != "") d <- d[!is.na(d$lcot), ]
  d$ww <- d[[wv]] / length(unique(d$cycle)); cv <- c("ns(age,4)*sex", "race", "cyc")
  if (!x %in% c("t1_low_income", "t1_low_edu")) cv <- c(cv, "edu_c", "inc_c"); if (ur) cv <- c(cv, "lucr"); if (extra != "") cv <- c(cv, extra)
  if (inter) { d$st <- droplevels(d$stage); ds <- svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = d)
    m <- svyglm(as.formula(paste(y, "~", x, "* st +", paste(cv, collapse = "+"))), design = ds); tt <- regTermTest(m, as.formula(paste0("~", x, ":st")))
    m2 <- svyglm(as.formula(paste(y, "~ st +", x, ": st +", paste(cv, collapse = "+"))), design = ds); cf <- summary(m2)$coefficients; k <- grep(paste0(":", x, "$|^st.*:", x), rownames(cf))
    return(list(p = tt$p, stage = sub("^st", "", sub(":.*", "", rownames(cf)[k])), est = cf[k, 1], se = cf[k, 2], vcov = vcov(m2)[k, k])) }
  ds <- svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = d)
  s <- summary(svyglm(as.formula(paste(y, "~", x, "+", paste(cv, collapse = "+"))), design = ds))$coefficients; c(est = s[x, 1], se = s[x, 2]) }
out <- list(); chunk_dir <- file.path(DIR$results, "chunks_followup"); dir.create(chunk_dir, showWarnings = FALSE)
for (i in seq_len(nrow(REL))) { x <- REL$exposure[i]; y <- REL$outcome[i]; tr <- REL$tier[i]; fn <- file.path(chunk_dir, paste0(x, "_", y, ".rds"))
  if (file.exists(fn)) { out[[paste(x, y)]] <- readRDS(fn); next }; msg("Follow up", x, y)
  if (tr == 2) { d <- t2data(x); wv <- "w"; ur <- grepl("^URX", x) } else { d <- D; wv <- "WTMEC2YR"; ur <- FALSE }
  ii <- match(d$SEQN, ALT$SEQN); keep <- c("full", paste0("loo_", CORE), if (y == "disp") c("cl_glyc", "cl_red"), if (y == "dys") "cl_alc")
  loo <- do.call(rbind, lapply(keep, function(k) { d$yy <- ALT$alts[[k]][ii, y]; r <- tryCatch(fitx(d, x, "yy", wv, ur), error = function(e) c(est = NA, se = NA)); data.frame(version = k, est = r[1], se = r[2]) }))
  out[[paste(x, y)]] <- list(exposure = x, outcome = y, tier = tr, loo = loo, stage = tryCatch(fitx(d, x, y, wv, ur, inter = TRUE), error = function(e) NULL),
                             smoking = if (tr == 2) tryCatch(fitx(d, x, y, wv, ur, extra = "lcot + smk_adj"), error = function(e) NULL) else NULL)
  saveRDS(out[[paste(x, y)]], fn) }
# scale by life stage
wsd <- function(v, w) { m <- sum(v * w) / sum(w); sqrt(sum((v - m)^2 * w) / sum(w)) }
sds <- expand.grid(outcome = c("disp", "dys"), sex = c("Female", "Male"), stage = levels(D$stage), stringsAsFactors = FALSE) %>% rowwise() %>%
  mutate(sd = { i <- D$stage == stage & D$sex == sex; wsd(D[[outcome]][i], D$WTMEC2YR[i]) }) %>% ungroup()
for (y in c("disp", "dys", "sexshift")) { z <- rep(NA, nrow(D)); for (k in levels(D$stage)) { i <- D$stage == k; w <- D$WTMEC2YR[i]; m <- sum(D[[y]][i] * w) / sum(w); z[i] <- (D[[y]][i] - m) / wsd(D[[y]][i], w) }; D[[paste0(y, "_z")]] <- z }
sig <- Filter(function(o) o$tier == 1 && !is.null(o$stage) && o$stage$p < 0.05, out)
scale <- do.call(rbind, lapply(sig, function(o) do.call(rbind, lapply(c(o$outcome, paste0(o$outcome, "_z")), function(yy) { r <- fitx(D, o$exposure, yy, "WTMEC2YR", FALSE, inter = TRUE)
  dif <- function(a, b) { if (!all(c(a, b) %in% r$stage)) return(c(NA, NA, NA)); cv <- setNames(rep(0, length(r$stage)), r$stage); cv[a] <- 1; cv[b] <- -1; e <- sum(cv * r$est); se <- sqrt(drop(t(cv) %*% r$vcov %*% cv)); c(e, e - 1.96 * se, e + 1.96 * se) }
  sc <- dif("SC", "SD"); la <- dif("LA", "SD")
  data.frame(exposure = o$exposure, outcome = o$outcome, scale = ifelse(grepl("_z$", yy), "within stage", "whole cohort"), stage = r$stage, est = r$est,
             SC_SD = sc[1], SC_SD_lo = sc[2], SC_SD_hi = sc[3], LA_SD = la[1], LA_SD_lo = la[2], LA_SD_hi = la[3]) }))))
save_res(list(relevant = REL, followup = out, stage_sd = sds, scale = scale), "screen_followup")
msg("Follow up done for", length(out), "associations")
