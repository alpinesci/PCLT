# =============================================================================
# 42_meno_clocks.R
# Secondary analysis: do age trained clocks register menopause as ageing?
# Females 40 to 60, menstruating (reference) versus natural menopause (hysterectomy
# reported separately); primary excludes current hormone therapy users (systemic
# estrogen prescription, or current use by direct question to 2011 to 2012).
# Clocks: blood PhenoAge (1999 to 2010) and KDM, acceleration as in module 22.
# Models (survey weighted; ns(age, 3); cycle): M1 status; M2 + sex axis position (PC1,
# positive = toward males); M3 + displacement; M4 + both + dysregulation.
# Sensitivity: M2 to M4 with the PCLT measures recomputed without the clock's markers.
# Output: output/results/meno_clocks.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
AN <- load_der("analysis"); D <- AN$D; CV <- load_der("covariates"); CB <- load_der("clocks_blood_participants")
PH_MARK <- c("LBDSALSI", "LBDSCRSI", "LBDSGLSI", "LBDLYMNO", "LBXMCVSI", "LBXRDW", "LBXSAPSI", "LBXWBCSI")
KDM_MARK <- c("LBDSCHSI", "LBXGH", "LBDSALSI", "LBDSCRSI", "LBXSAPSI", "LBDSBUSI")
full <- measures(D, as.matrix(D[, CORE])); invariant(cor(full$pc1, D$pc1) > 0.999, "measures() reproduces the sex axis position")
alt <- lapply(list(PhenoAge = PH_MARK, KDM = KDM_MARK), function(m) { r <- measures(D, as.matrix(D[, setdiff(CORE, m)])); data.frame(SEQN = D$SEQN, pc1_x = r$pc1 * sign(cor(r$pc1, D$pc1)), disp_x = r$disp, dys_x = r$dys) })
B <- D %>% dplyr::select(SEQN, sex, age, cycle, WTMEC2YR, psu, strat, pc1, disp, dys) %>% left_join(CV %>% dplyr::select(SEQN, meno, est_sys, ht_direct), by = "SEQN") %>%
  filter(sex == "Female", age >= 40, age <= 60, meno %in% c("menstruating", "natural", "hysterectomy")) %>%
  mutate(status = relevel(factor(meno), "menstruating"), ht_current = est_sys %in% 1 | ht_direct %in% 1, cyc = factor(cycle))
fit <- function(d, rhs) { d$ww <- d$WTMEC2YR / length(unique(d$cycle)); ds <- svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = d)
  s <- summary(svyglm(as.formula(paste("acc ~ status + ns(age, 3) + cyc", rhs)), design = ds))$coefficients
  do.call(rbind, lapply(c("statusnatural", "statushysterectomy"), function(k) data.frame(term = k, est = s[k, 1], lo = s[k, 1] - 1.96 * s[k, 2], hi = s[k, 1] + 1.96 * s[k, 2]))) }
run <- function(clock, include_ht) {
  acc <- if (clock == "PhenoAge") CB$pheno_data %>% rename(acc = paa) else CB$kdm_data %>% rename(acc = kaa)
  d <- B %>% inner_join(acc, by = "SEQN") %>% left_join(alt[[clock]], by = "SEQN"); if (!include_ht) d <- d[!d$ht_current, ]
  M <- list(M1 = "", M2 = "+ pc1", M3 = "+ disp", M4 = "+ pc1 + disp + dys", M2x = "+ pc1_x", M3x = "+ disp_x", M4x = "+ pc1_x + disp_x + dys_x")
  out <- do.call(rbind, lapply(names(M), function(m) cbind(clock = clock, sample = ifelse(include_ht, "including current HT users", "excluding current HT users"), model = m, fit(d, M[[m]]))))
  attr(out, "n") <- table(d$status); out }
R <- list(); for (cl in c("PhenoAge", "KDM")) for (h in c(FALSE, TRUE)) { r <- run(cl, h); R[[paste(cl, h)]] <- list(est = r, n = attr(r, "n")) }
E <- do.call(rbind, lapply(R, `[[`, "est"))
decide <- function(cl) { e <- E[E$clock == cl & E$sample == "excluding current HT users" & E$term == "statusnatural", ]; g <- function(m) e[e$model == m, ]
  r1 <- g("M1")$lo > 0
  red <- function(m) 1 - g(m)$est / g("M1")$est; expl <- function(m) red(m) >= 0.5 || (g(m)$lo <= 0 & g(m)$hi >= 0)
  r2 <- r1 && expl("M2") && red("M3") < 0.5 && expl("M2x") && red("M3x") < 0.5
  list(clock = cl, rule1 = r1, rule2 = r2, reduction_M2 = red("M2"), reduction_M3 = red("M3"), reduction_M4 = red("M4"), reduction_M2x = red("M2x"), reduction_M3x = red("M3x")) }
dec <- lapply(c("PhenoAge", "KDM"), decide)
save_res(list(estimates = E, n = lapply(R, `[[`, "n"), decisions = dec), "meno_clocks")
for (x in dec) msg(x$clock, "| rule 1 (older after menopause):", x$rule1, "| rule 2 (sex axis explains):", x$rule2)
