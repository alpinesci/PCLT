# =============================================================================
# 70_descriptives.R
# Descriptive content of Supplementary Tables T1 (characteristics by cycle and KNHANES),
# T4 (analysis subsets), T5 (Tier 1 definitions and availability) and T6 (eligible
# Tier 2 chemicals with their NHANES labels), computed from the derived data and saved
# as aggregated tables, so that 93_tables.R runs on output/results alone.
# Output: output/results/descriptives.rds (aggregated; no participant level rows)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
D <- load_der("analysis")$D; CV <- load_der("covariates"); MO <- load_der("mortality_data")
D <- D %>% left_join(CV %>% dplyr::select(SEQN, ncond, BMXBMI, SMQ020, phq9, MORTSTAT, ELIGSTAT), by = "SEQN") %>% left_join(load_der("obesity_flag"), by = "SEQN")
wm <- function(x, w) weighted.mean(x, w, na.rm = TRUE)
desc <- function(d, lab) data.frame(group = lab, n = nrow(d), age_mean = round(wm(d$age, d$WTMEC2YR), 1), age_sd = round(sqrt(wm((d$age - wm(d$age, d$WTMEC2YR))^2, d$WTMEC2YR)), 1),
  female_pct = round(100 * wm(d$sex == "Female", d$WTMEC2YR), 1), nh_white_pct = round(100 * wm(d$RIDRETH1 %in% 3, d$WTMEC2YR), 1), nh_black_pct = round(100 * wm(d$RIDRETH1 %in% 4, d$WTMEC2YR), 1),
  hispanic_pct = round(100 * wm(d$RIDRETH1 %in% 1:2, d$WTMEC2YR), 1), college_pct_20plus = round(100 * wm(d$DMDEDUC2[d$age >= 20] %in% 4:5, d$WTMEC2YR[d$age >= 20]), 1),
  bmi_mean = round(wm(d$BMXBMI, d$WTMEC2YR), 1), chronic_disease_pct = round(100 * wm(d$ncond > 0, d$WTMEC2YR), 1),
  deaths_18_79 = sum(d$SEQN %in% MO$SEQN[MO$ev == 1]))
K <- load_der("knhanes")
T1 <- bind_rows(lapply(CYCLES, function(c) desc(D[D$cycle == c, ], c)), desc(D, "Pooled 1999 to 2018"),
  data.frame(group = "KNHANES 1998 to 2020 (12 shared biomarkers)", n = nrow(K), age_mean = round(wm(K$age, K$wt), 1), age_sd = round(sqrt(wm((K$age - wm(K$age, K$wt))^2, K$wt)), 1), female_pct = round(100 * wm(K$sex == 2, K$wt), 1)))
P5 <- load_der("clocks_dnam_participants")
T4 <- bind_rows(desc(D[D$SEQN %in% MO$SEQN, ], "Mortality sample (18 to 79, linkage eligible)"), desc(D[D$SEQN %in% P5$SEQN, ], "Methylation sample (50 to 79)"),
  desc(D[D$ncond %in% 0, ], "Chronic disease free"), desc(D[D$obesity %in% 0, ], "Not obese"), desc(D[D$age >= 18 & D$SMQ020 %in% 2, ], "Never smokers (18+)"),
  desc(D[D$age >= 18 & !is.na(D$phq9) & D$phq9 < 5, ], "Not depressed (PHQ-9 below 5)"))
S <- load_der("screen_data")
defs <- c(t1_cot_active = "Serum cotinine 10 ng/mL or more", t1_cot_active3 = "Serum cotinine 3 ng/mL or more (sensitivity threshold)", t1_smoke_current = "Current smoking (18+)",
  t1_cannabis_month = "Cannabis in the past month", t1_heavy_drink = "Heavy drinking (18+), versus everyone else", t1_inactive = "Physical inactivity (below 150 MET minutes a week as moderate equivalents; 420 below 18)",
  t1_sleep_short = "Sleep below 6 hours", t1_sleep_long = "Sleep above 9 hours", t1_obesity = "Obesity (BMI 30 or more, 20+)", t1_phq_sd = "PHQ-9 score per SD", t1_phq10 = "PHQ-9 10 or more",
  t1_low_income = "Lower income (poverty income ratio, per SD, reversed)", t1_low_edu = "Less than high school (20+)", t1_food_insecure = "Low or very low household food security", t1_uninsured = "No health insurance",
  s_heavy_vs_current = "Heavy drinking versus other current drinkers (sensitivity)", s_heavy_vs_abstainer = "Heavy drinking versus lifetime abstainers (sensitivity)")
T5 <- do.call(rbind, lapply(names(defs), function(x) data.frame(exposure = x, definition = defs[[x]], cycles = paste(substr(sort(unique(S$cycle[!is.na(S[[x]])])), 3, 4), collapse = ","), n = sum(!is.na(S[[x]])))))
E <- load_der("tier2_eligibility"); idx <- load_der("header_index")
lab <- sapply(E$tier2, function(v) { f <- idx$path[idx$var == v][1]; x <- tryCatch(read_xpt(f, n_max = 1, col_select = all_of(v)), error = function(e) NULL); if (is.null(x)) "" else as.character(attr(x[[v]], "label")) })
T6 <- E$inventory %>% filter(var %in% E$tier2) %>% mutate(label = lab[var], detection_discovery_pct = round(100 * detA, 1), detection_replication_pct = round(100 * detB, 1)) %>%
  dplyr::select(var, label, cycles, nA_cyc, nB_cyc, detection_discovery_pct, detection_replication_pct)
save_res(list(T1 = T1, T4 = T4, T5 = T5, T6 = T6), "descriptives")
msg("Descriptive tables saved")
