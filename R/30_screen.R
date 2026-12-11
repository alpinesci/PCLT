# =============================================================================
# 30_screen.R
# Exposure screen. Outcomes: displacement, sex axis shift and
# dysregulation (pooled core panel, ages 12 to 79). Survey weighted linear models
# adjusted for a natural spline of age by sex, race and ethnicity, cycle, and
# (except for socioeconomic exposures) education and income; urinary analytes also
# for log urinary creatinine. Weights: examination weights (Tier 1) or each file's
# subsample weight (Tier 2), divided by the number of cycles contributing.
# Fitted in five sets: discovery (alternating cycles), replication, pooled, and the
# temporal split (1999 to 2008, 2009 to 2018).
# Rules: discovery FDR 5% within tier and outcome; replication same direction and
# p below 0.05; labels by pooled effect: relevant (0.10 SD or more), replicated but
# small (0.05 to 0.10), negligible (below 0.05).
# Heavy drinking (more than 14 drinks a week for males, 7 for females): primary
# versus everyone else; sensitivity versus other current drinkers; versus lifetime
# abstainers. The two sensitivity comparisons are not part of the FDR families.
# Output: output/results/screen.rds ; output/derived/screen_data.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
D <- load_der("analysis")$D %>% dplyr::select(SEQN, cycle, sex, age, WTMEC2YR, strat, psu, RIDRETH1, DMDEDUC2, INDFMPIR, disp, sexshift, dys)
CV <- load_der("covariates"); L <- load_der("tier2_long")
D <- D %>% left_join(CV %>% dplyr::select(SEQN, LBXCOT, URXUCR, SMQ020, SMQ040, can, dpw, abstainer, modeq, sleep, phq9, FSDHH, ins, BMXBMI), by = "SEQN") %>% mutate(
  t1_cot_active = as.numeric(LBXCOT >= 10), t1_cot_active3 = as.numeric(LBXCOT >= 3),
  t1_smoke_current = ifelse(age < 18, NA, ifelse(SMQ020 %in% 2, 0, ifelse(SMQ020 %in% 1 & SMQ040 %in% 1:2, 1, ifelse(SMQ020 %in% 1 & SMQ040 %in% 3, 0, NA)))),
  t1_cannabis_month = can,
  heavy = as.numeric(dpw > ifelse(sex == "Male", 14, 7)),
  t1_heavy_drink = ifelse(age < 18, NA, heavy),
  s_heavy_vs_current = ifelse(age < 18 | is.na(dpw) | dpw == 0, NA, heavy),
  s_heavy_vs_abstainer = ifelse(age < 18, NA, ifelse(heavy %in% 1, 1, ifelse(abstainer %in% 1, 0, NA))),
  t1_inactive = ifelse(is.na(modeq), NA, as.numeric(modeq < ifelse(age < 18, 420, 150))),
  t1_sleep_short = ifelse(is.na(sleep), NA, as.numeric(sleep < 6)), t1_sleep_long = ifelse(is.na(sleep), NA, as.numeric(sleep > 9)),
  t1_obesity = ifelse(age < 20 | is.na(BMXBMI), NA, as.numeric(BMXBMI >= 30)),
  t1_phq_sd = phq9 / sd(phq9, na.rm = TRUE), t1_phq10 = ifelse(is.na(phq9), NA, as.numeric(phq9 >= 10)),
  t1_low_income = -INDFMPIR / sd(INDFMPIR, na.rm = TRUE), t1_low_edu = ifelse(age < 20, NA, ifelse(DMDEDUC2 %in% 1:2, 1, ifelse(DMDEDUC2 %in% 3:5, 0, NA))),
  t1_food_insecure = ifelse(FSDHH %in% 1:2, 0, ifelse(FSDHH %in% 3:4, 1, NA)), t1_uninsured = ifelse(ins %in% 1, 0, ifelse(ins %in% 2, 1, NA)),
  edu_c = factor(ifelse(age < 20, "u20", ifelse(DMDEDUC2 %in% 1:2, "lt", ifelse(DMDEDUC2 %in% 3, "hs", ifelse(DMDEDUC2 %in% 4:5, "gt", "mis"))))),
  inc_c = factor(ifelse(is.na(INDFMPIR), "mis", as.character(cut(INDFMPIR, c(-1, 1.3, 3.5, 6))))), race = factor(RIDRETH1), cyc = factor(cycle), lucr = log(URXUCR))
D$t1_sleep_short[D$t1_sleep_long %in% 1] <- NA; D$t1_sleep_long[D$t1_sleep_short %in% 1] <- NA
save_der(D, "screen_data")
T1 <- grep("^t1_", names(D), value = TRUE); S1 <- grep("^s_", names(D), value = TRUE); T2 <- unique(L$var)
SETS <- list(A = function(c) c %in% HALF_A, B = function(c) !(c %in% HALF_A), pooled = function(c) TRUE, early = function(c) c %in% EARLY, late = function(c) !(c %in% EARLY))

fit1 <- function(d, x, y, wv, urinary) {
  d <- d[!is.na(d[[x]]) & !is.na(d[[y]]) & !is.na(d[[wv]]) & d[[wv]] > 0, ]; if (urinary) d <- d[is.finite(d$lucr), ]
  if (nrow(d) < 200 || length(unique(d[[x]])) < 2) return(c(NA, NA, NA, nrow(d)))
  d$ww <- d[[wv]] / length(unique(d$cycle)); cv <- c("ns(age,4)*sex", "race"); if (length(unique(d$cycle)) > 1) cv <- c(cv, "cyc")
  if (!x %in% c("t1_low_income", "t1_low_edu")) cv <- c(cv, "edu_c", "inc_c"); if (urinary) cv <- c(cv, "lucr")
  m <- tryCatch(svyglm(as.formula(paste(y, "~", x, "+", paste(cv, collapse = "+"))), design = svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = d)), error = function(e) NULL)
  if (is.null(m)) return(c(NA, NA, NA, nrow(d))); s <- summary(m)$coefficients; c(s[x, 1], s[x, 2], s[x, 4], nrow(d))
}
t2data <- function(x) {   # Tier 2 exposure as within cycle z score of log concentration (subsample weights)
  s <- L[L$var == x, ]; d <- D %>% inner_join(s %>% dplyr::select(SEQN, value, w), by = "SEQN"); d$w[is.na(d$w)] <- d$WTMEC2YR[is.na(d$w)]
  d <- d[d$value > 0, ]; d[[x]] <- NA
  for (cy in unique(d$cycle)) { i <- d$cycle == cy; lv <- log(d$value[i]); ww <- d$w[i]; m <- sum(lv * ww) / sum(ww); d[[x]][i] <- (lv - m) / sqrt(sum((lv - m)^2 * ww) / sum(ww)) }
  d }
run <- function(x, tier) {
  if (tier == 2) { d <- t2data(x); wv <- "w"; ur <- grepl("^URX", x) } else { d <- D; wv <- "WTMEC2YR"; ur <- FALSE }
  do.call(rbind, lapply(c("disp", "sexshift", "dys"), function(y) do.call(rbind, lapply(names(SETS), function(sn) {
    r <- fit1(d[SETS[[sn]](d$cycle), ], x, y, wv, ur); data.frame(tier = tier, exposure = x, outcome = y, set = sn, est = r[1], se = r[2], p = r[3], n = r[4]) })))) }
chunk_dir <- file.path(DIR$results, "chunks_screen"); dir.create(chunk_dir, showWarnings = FALSE)
todo <- c(paste0("1|", T1), paste0("9|", S1), paste0("2|", T2))
for (k in todo) { fn <- file.path(chunk_dir, paste0(sub("\\|", "_", k), ".rds")); if (file.exists(fn)) next
  p <- strsplit(k, "\\|")[[1]]; msg("Screen", p[2]); fam <- ifelse(p[1] == "9", "sensitivity", "screen"); r <- run(p[2], ifelse(p[1] == "2", 2, 1)); r$family <- fam; saveRDS(r, fn) }
R <- do.call(rbind, lapply(list.files(chunk_dir, full.names = TRUE), readRDS))
R$family <- ifelse(R$exposure %in% S1, "sensitivity", "screen")   # sensitivity comparisons are outside the FDR families
MJ <- load_res("mortality")$main; MJ <- MJ[MJ$analysis == "Primary" & MJ$model == "joint", ]; HRJ <- setNames(MJ$est, MJ$term)   # joint hazard ratios per SD
W <- R %>% pivot_wider(id_cols = c(tier, family, exposure, outcome), names_from = set, values_from = c(est, se, p, n))
W <- W %>% group_by(family, tier, outcome) %>% mutate(q_A = ifelse(family == "screen", p.adjust(p_A, "BH"), NA), q_early = ifelse(family == "screen", p.adjust(p_early, "BH"), NA)) %>% ungroup() %>%
  mutate(disc = q_A < 0.05, repl = disc & sign(est_B) == sign(est_A) & p_B < 0.05, repl = !is.na(repl) & repl,
         disc_t = q_early < 0.05, repl_t = !is.na(disc_t) & disc_t & sign(est_late) == sign(est_early) & p_late < 0.05,
         size = abs(est_pooled), label = ifelse(size >= 0.10, "Relevant", ifelse(size >= 0.05, "Replicated but small", "Negligible")),
         mort_equiv = ifelse(outcome == "disp", HRJ["disp"]^est_pooled, ifelse(outcome == "dys", HRJ["dys"]^est_pooled, NA)))
fam <- W %>% filter(family == "screen") %>% group_by(tier, outcome) %>% summarise(n = n())
invariant(all(fam$n[fam$tier == 1] == 15), "Tier 1 FDR families have 15 exposures per outcome")
invariant(all(fam$n[fam$tier == 2] == 86), "Tier 2 FDR families have 86 analytes per outcome")
invariant(!any(W$exposure[W$family == "screen"] %in% S1) && all(W$family[W$exposure %in% S1] == "sensitivity"), "sensitivity comparisons excluded from the FDR families")
invariant(sum(W$repl & W$label == "Relevant" & W$family == "screen") == 43, "43 relevant replicated associations including the cotinine 3 ng/mL sensitivity threshold")
invariant(sum(W$repl & W$label == "Relevant" & W$family == "screen" & W$exposure != "t1_cot_active3") == 41, "41 relevant associations reported (sensitivity threshold excluded)")
save_res(list(results = R, summary = W, tier1 = T1, sensitivity = S1, tier2 = T2), "screen")
msg("Replicated and relevant:", sum(W$repl & W$label == "Relevant" & W$family == "screen"))
