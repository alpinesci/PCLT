# =============================================================================
# 50_knhanes_read.R
# KNHANES 1998 to 2020 raw SAS files (data/knhanes/*.sas7bdat, as downloaded).
#  - the 12 biomarkers shared with the NHANES core panel: ALT, AST, platelets, urea,
#    total cholesterol, creatinine, haemoglobin, HbA1c, haematocrit, red cells,
#    triglycerides, white cells (survey years in which all 12 were measured)
#  - ages 12 to 79, complete cases; examination weight (wt_itvex, or wt_ex where
#    wt_itvex is absent) divided by the number of survey years pooled
#  - menopause items (2010 onward): LW_ms (menstruating), LW_mp_e (reason for
#    menopause), LW_mp_a (age at menopause)
# Output: output/derived/knhanes.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
KV <- c("he_alt", "he_ast", "he_bplt", "he_bun", "he_chol", "he_crea", "he_hb", "he_hba1c", "he_hct", "he_rbc", "he_tg", "he_wbc")
fs <- list.files(DIR$knhanes, pattern = "\\.sas7bdat$", ignore.case = TRUE, full.names = TRUE)
K <- bind_rows(lapply(fs, function(f) {
  nm <- names(read_sas(f, n_max = 0)); low <- tolower(nm)
  if (!all(KV %in% low)) { msg("Skipped (not all 12 biomarkers):", basename(f)); return(NULL) }
  want <- c("year", "age", "sex", "psu", "kstrata", "wt_itvex", "wt_ex", KV, "lw_ms", "lw_mp", "lw_mp_e", "lw_mp_a")
  x <- as.data.frame(zap_labels(read_sas(f, col_select = any_of(nm[low %in% want])))); names(x) <- tolower(names(x))
  x$w <- if ("wt_itvex" %in% names(x)) x$wt_itvex else x$wt_ex
  msg(basename(f), nrow(x)); x[, intersect(c("year", "age", "sex", "psu", "kstrata", "w", KV, "lw_ms", "lw_mp", "lw_mp_e", "lw_mp_a"), names(x))]
}))
K <- K %>% filter(age >= 12, age <= 79, !is.na(w), w > 0)
K <- K[complete.cases(K[, KV]), ]
K$wt <- K$w / length(unique(K$year))
save_der(K, "knhanes")
msg("KNHANES:", nrow(K), "participants aged 12 to 79 with all 12 biomarkers;", length(unique(K$year)), "survey years:", paste(sort(unique(K$year)), collapse = ", "))
