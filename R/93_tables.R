# =============================================================================
# 93_tables.R
# Supplementary Tables T1 to T11 (CSV), from derived datasets and saved results.
#  T1 participant characteristics by cycle and for KNHANES
#  T2 the 40 core panel biomarkers: coverage, assay comparability, harmonisation
#  T3 harmonisation rules (chronic disease, menopause, hormone therapy, alcohol)
#  T4 characteristics of the analysis subsets
#  T5 Tier 1 exposure definitions and availability
#  T6 eligible Tier 2 chemicals (cycles, detection, sample size per half)
#  T7 full exposure screen results (and the heavy drinking sensitivity comparisons)
#  T8 the original 2013 to 2016 exposure screen on the 54 biomarker panel (Supplementary Information)
# Runs on output/results alone (descriptive tables from 70_descriptives.R).
# Output: output/tables/T1 ... T11 (.csv)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
TB <- function(x, n) write.csv(x, file.path(DIR$tables, paste0(n, ".csv")), row.names = FALSE)
DS <- load_res("descriptives")   # aggregated descriptive tables from 70_descriptives.R
T1 <- DS$T1
TB(T1, "T1_characteristics")

E0 <- load_res("e0_assay")
T2 <- data.frame(biomarker = CORE_NAMES[CORE], nhanes_variable = CORE, alias_1999_2002 = sapply(CORE, function(v) if (is.null(ALIAS[[v]])) "" else ALIAS[[v]]),
  min_coverage_pct = round(100 * apply(E0$coverage[, CORE], 2, min), 1), max_abs_cycle_step_sd = round(apply(abs(E0$steps[CORE, ]), 1, max), 2), assay_stable = CORE %in% E0$stable,
  note = ifelse(CORE == "LBDSCRSI", "1999 to 2000 recalibrated (standard = 1.013 x original + 0.147 mg/dL)", ifelse(CORE == "LBDHDDSI", "precipitation method to 2002, direct method from 2003", "")))
TB(T2, "T2_core_panel")

T3 <- data.frame(item = c("Chronic disease (ages 20+)", "COPD", "Menstruating", "Natural menopause", "Hysterectomy", "Hormone therapy, current", "Hormone therapy, ever", "Drinks per week", "Lifetime abstainer", "KNHANES menopause"),
  rule = c("Arthritis (MCQ160A), cardiovascular disease (MCQ160B to E: heart failure, coronary heart disease, angina, heart attack), stroke (MCQ160F), COPD, cancer (MCQ220), diabetes (DIQ010 = 1; borderline not counted)",
           "Emphysema (MCQ160G) or chronic bronchitis (MCQ160K) in all cycles; single COPD item (MCQ160O) from 2013 as sensitivity",
           "1999 to 2002: RHQ030 = 1; 2003 to 2018: RHQ031 = 1 (wording change noted)",
           "1999 to 2002: RHQ040 = 5 without hysterectomy; 2003 to 2012: RHD042 = 7 with RHD280 = 2; 2013 to 2018: RHD043 = 7",
           "1999 to 2012: no regular periods and RHD280 = 1; 2013 to 2018: RHD043 = 3",
           "Direct items RHQ558, RHQ566, RHQ574, RHQ584 still taking (to 2011 to 2012); systemic estrogen prescriptions (RXQ_RX, list fixed before modelling; topical, vaginal and cream preparations excluded) in all cycles",
           "RHQ540", "ALQ120Q x ALQ120U x ALQ130 to 2016 (past year non drinkers = 0); ALQ121 frequency categories x ALQ130 in 2017 to 2018; heavy: more than 14 (males) or 7 (females) drinks per week",
           "Fewer than 12 drinks in any year and in the lifetime (ALQ100, ALD100 or ALQ101 = 2 and ALQ110 = 2), 1999 to 2016; never had a drink (ALQ111 = 2), 2017 to 2018",
           "2010 to 2013: menstruating LW_ms = 2, natural LW_mp = 3, surgical LW_mp = 4; 2014 to 2020: menstruating LW_ms = 2, natural LW_ms = 5, surgical LW_ms = 6"))
TB(T3, "T3_harmonisation")

T4 <- DS$T4
TB(T4, "T4_subsets")

SC <- load_res("screen"); T5 <- DS$T5
TB(T5, "T5_tier1_definitions")

T6 <- DS$T6
TB(T6, "T6_tier2_chemicals")

T7 <- SC$summary %>% transmute(family, tier, exposure, outcome, n_pooled, est_discovery = est_A, p_discovery = p_A, q_discovery = q_A, est_replication = est_B, p_replication = p_B,
  est_pooled, se_pooled, est_1999_2008 = est_early, est_2009_2018 = est_late, replicated = repl, replicated_temporal = repl_t, size_category = ifelse(size >= 0.10, "0.10 SD or more", ifelse(size >= 0.05, "0.05 to 0.10 SD", "below 0.05 SD")), label = ifelse(repl, label, "Not replicated"),
  sensitivity_threshold = exposure == "t1_cot_active3",
  mortality_equivalent_hr_illustrative = ifelse(repl & label == "Relevant", mort_equiv, NA),
  mortality_equivalent_note = ifelse(repl & label == "Relevant", "Illustrative only: chains two associations (exposure with the component; component with mortality, joint model hazard ratio per SD); not an effect estimate", ""))
TB(T7, "T7_exposure_screen")
S13 <- load_res("screen2013")
T8 <- do.call(rbind, lapply(names(S13$tables), function(y) cbind(outcome = c(y_age = "Displacement (54 biomarkers)", y_sex = "Sex axis shift (54 biomarkers)", y_dys = "Dysregulation (54 biomarkers)")[[y]], S13$tables[[y]])))
TB(T8, "T8_exposure_screen_2013_2016")
MD <- load_res("meno_decomposition")
T9 <- do.call(rbind, lapply(c("core", "shared_nhanes", "shared_knhanes"), function(s) do.call(rbind, lapply(names(MD[[s]]), function(k) cbind(panel = s, contrast = k, MD[[s]][[k]]$biomarker)))))
TB(T9, "T9_menopause_decomposition")
XC <- load_res("mortality_crossclass")
T10 <- XC$nine %>% left_join(reshape(XC$mort10, idvar = "group", timevar = "sex", direction = "wide"), by = "group")
TB(T10, "T10_displacement_dysregulation_thirds"); TB(data.frame(contrast = rownames(XC$contrasts), XC$contrasts), "T10b_crossclass_contrasts")
# T11 exposure footprints by life stage, by sex and with menopausal status (secondary analysis);
# the 15 associations with an adverse direction (obesity with the sex axis shift not reported)
FS <- load_res("footprint_sex"); EXN <- c(t1_cot_active = "Serum cotinine 10 ng/mL or more", t1_food_insecure = "Food insecurity", t1_heavy_drink = "Heavy drinking", t1_inactive = "Physical inactivity",
  t1_low_edu = "Less than high school", t1_low_income = "Lower income", t1_phq10 = "Depressive symptoms (PHQ-9 10 or more)", t1_sleep_long = "Long sleep", t1_sleep_short = "Short sleep", t1_smoke_current = "Current smoking")
d3 <- function(v) if (any(is.na(v))) c(NA, NA, NA) else round(v, 3)
T11 <- do.call(rbind, lapply(FS$models[FS$summary$adverse], function(r) { row <- data.frame(exposure = EXN[[r$exposure]], component = c(disp = "Displacement", dys = "Dysregulation")[[r$outcome]])
  for (v in c("pooled", "male", "female", "female_meno")) { lab <- c(pooled = "both_sexes", male = "men", female = "women", female_meno = "women_adjusted_menopause")[[v]]
    for (k in c("SC_SD", "LA_SD")) { z <- d3(r[[v]][[k]]); row[[paste0(lab, "_", k)]] <- z[1]; row[[paste0(lab, "_", k, "_lo")]] <- z[2]; row[[paste0(lab, "_", k, "_hi")]] <- z[3] }
    row[[paste0(lab, "_remains_larger")]] <- isTRUE((r[[v]]$SC_SD[1] > 0 && r[[v]]$SC_SD[2] > 0) || (r[[v]]$LA_SD[1] > 0 && r[[v]]$LA_SD[2] > 0)) }
  row$p_stage_pattern_differs_by_sex <- signif(r$p_three_way, 2); row }))
T11$note <- "Within stage estimates, outcomes standardised within stage (within sex for the sex specific columns); SC_SD and LA_SD: Sexual Convergence and Late Adulthood minus Sexual Divergence"
TB(T11, "T11_footprints_by_sex")
msg("Tables T1 to T11 saved")
