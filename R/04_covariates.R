# =============================================================================
# 04_covariates.R
# Participant level covariates for all examined and interviewed participants of
# the ten cycles, harmonised as follows:
#  - chronic disease: arthritis, cardiovascular disease (congestive heart failure,
#    coronary heart disease, angina, heart attack), stroke, COPD (emphysema or
#    chronic bronchitis in every cycle; the single COPD item exists from 2013),
#    cancer, diabetes (borderline not counted)
#  - smoking status, BMI, mortality linkage (2019 public use files)
#  - menopausal status (crosswalk: RHQ030/RHQ040 in 1999 to 2002; RHQ031/RHD042
#    with RHD280 in 2003 to 2012; RHQ031/RHD043 in 2013 to 2018)
#  - hormone therapy: direct "still taking" items to 2011 to 2012; systemic
#    estrogen prescriptions in all cycles
#  - Tier 1 exposure raw variables, cotinine, urinary creatinine
#  - CRP and lymphocyte percent (PhenoAge), systolic blood pressure (KDM),
#    folate forms and vitamin D (2011 to 2016), dietary supplements (2011 to 2016),
#    age in months and menarche (youth obesity)
# Note: SAS stores zero exactly; tests for zero (for example ALQ120Q = 0) are exact in R.
# Output: output/derived/covariates.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a
col <- function(d, v) if (!is.null(d) && v %in% names(d)) d[[v]] else rep(NA_real_, if (is.null(d)) 0 else nrow(d))
is1 <- function(x) !is.na(x) & x == 1

rows <- list()
for (cy in CYCLES) {
  msg("Covariates", cy)
  demo <- read_nh(cy, "DEMO")
  d <- data.frame(SEQN = demo$SEQN, cycle = cy, agemos = col(demo, "RIDEXAGM") %||% NA)
  if (all(is.na(d$agemos))) d$agemos <- col(demo, "RIDAGEEX")
  # chronic disease
  m <- read_nh(cy, "MCQ"); q <- read_nh(cy, "DIQ")
  mm <- data.frame(SEQN = m$SEQN, arth = is1(col(m, "MCQ160A")),
    cvd = is1(col(m, "MCQ160B")) | is1(col(m, "MCQ160C")) | is1(col(m, "MCQ160D")) | is1(col(m, "MCQ160E")),
    stroke = is1(col(m, "MCQ160F")), copd = is1(col(m, "MCQ160G")) | is1(col(m, "MCQ160K")),
    copd_o = is1(col(m, "MCQ160O")), cancer = is1(col(m, "MCQ220")))
  d <- d %>% left_join(mm, by = "SEQN") %>% left_join(data.frame(SEQN = q$SEQN, diab = is1(q$DIQ010)), by = "SEQN")
  for (k in c("arth", "cvd", "stroke", "copd", "copd_o", "cancer", "diab")) d[[k]][is.na(d[[k]])] <- FALSE
  d$ncond <- with(d, arth + cvd + stroke + copd + cancer + diab)
  # smoking
  s <- read_nh(cy, "SMQ")
  smk <- with(s, ifelse(SMQ020 %in% 2, "never", ifelse(SMQ020 %in% 1 & SMQ040 %in% 3, "former", ifelse(SMQ020 %in% 1 & SMQ040 %in% 1:2, "current", "missing"))))
  d <- d %>% left_join(data.frame(SEQN = s$SEQN, smk = smk, SMQ020 = s$SMQ020, SMQ040 = s$SMQ040), by = "SEQN")
  d$smk[is.na(d$smk)] <- "missing"
  # body measures and blood pressure
  b <- read_nh(cy, "BMX"); d <- d %>% left_join(b[, intersect(c("SEQN", "BMXBMI", "BMDBMIC"), names(b))], by = "SEQN")
  bp <- read_nh(cy, "BPX"); sy <- intersect(paste0("BPXSY", 1:4), names(bp))
  d <- d %>% left_join(data.frame(SEQN = bp$SEQN, sbp = rowMeans(bp[, sy], na.rm = TRUE)), by = "SEQN"); d$sbp[is.nan(d$sbp)] <- NA
  # menopausal status, age at last period, hormone therapy (questionnaire)
  r <- read_nh(cy, "RHQ")
  reg <- if ("RHQ030" %in% names(r)) r$RHQ030 else r$RHQ031
  hyst <- col(r, "RHD280")
  if ("RHQ040" %in% names(r)) { nat <- r$RHQ040 %in% 5 & !(hyst %in% 1); hy <- reg %in% 2 & hyst %in% 1
  } else if ("RHD042" %in% names(r)) { nat <- r$RHD042 %in% 7 & hyst %in% 2; hy <- reg %in% 2 & hyst %in% 1
  } else { nat <- r$RHD043 %in% 7; hy <- r$RHD043 %in% 3 }
  meno <- ifelse(reg %in% 1, "menstruating", ifelse(reg %in% 2 & nat, "natural", ifelse(hy, "hysterectomy", "other")))
  cur <- intersect(c("RHQ558", "RHQ566", "RHQ574", "RHQ584"), names(r))
  htd <- if (length(cur)) as.numeric(rowSums(sapply(cur, function(k) is1(r[[k]]))) > 0) else rep(NA_real_, nrow(r))
  if (length(cur)) htd[r$RHQ540 %in% 2] <- 0
  d <- d %>% left_join(data.frame(SEQN = r$SEQN, meno = meno, RHQ010 = col(r, "RHQ010"), RHQ060 = col(r, "RHQ060"),
                                  RHQ540 = col(r, "RHQ540"), ht_direct = htd), by = "SEQN")
  # hormone therapy (prescriptions): systemic estrogen preparations, list fixed before modelling
  rx <- read_nh(cy, "RXQ_RX"); dv <- toupper(as.character(if ("RXDDRUG" %in% names(rx)) rx$RXDDRUG else rx$RXD240B))
  est <- grepl("ESTRADIOL|ESTROGEN|ESTROPIPATE|ESTRONE|PREMARIN|PREMPRO|PREMPHASE|ESTRACE|ESTRATEST|CLIMARA|VIVELLE|ESTRADERM|OGEN|MENEST|CENESTIN|FEMHRT|ACTIVELLA|PREFEST|COMBIPATCH|ALORA|ESCLIM", dv) & !grepl("ESTRAMUSTINE", dv)
  sysm <- est & !grepl("TOPICAL|VAGINAL|CREAM", dv)
  e <- data.frame(SEQN = rx$SEQN, est_sys = as.integer(sysm), est_top = as.integer(est & !sysm)) %>% group_by(SEQN) %>% summarise(est_sys = max(est_sys), est_top = max(est_top))
  d <- d %>% left_join(e, by = "SEQN")
  # Tier 1 raw variables
  a <- read_nh(cy, "ALQ")
  if (!is.null(a)) {
    if ("ALQ121" %in% names(a)) {
      fr <- c(`0` = 0, `1` = 7, `2` = 6, `3` = 3.5, `4` = 2, `5` = 1, `6` = 2.5 / 4.33, `7` = 1 / 4.33, `8` = 9 / 52, `9` = 4.5 / 52, `10` = 1.5 / 52)
      dpw <- fr[as.character(a$ALQ121)] * ifelse(a$ALQ130 < 100, a$ALQ130, NA)
      dpw[a$ALQ121 %in% 0] <- 0; dpw[col(a, "ALQ111") %in% 2] <- 0
    } else {
      u <- c(`1` = 1, `2` = 1 / 4.33, `3` = 1 / 52)[as.character(a$ALQ120U)]
      dpw <- ifelse(a$ALQ120Q < 400, a$ALQ120Q, NA) * u * ifelse(a$ALQ130 < 100, a$ALQ130, NA)
      dpw[a$ALQ120Q %in% 0] <- 0; dpw[a$ALQ110 %in% 2] <- 0
      if ("ALQ101" %in% names(a)) dpw[a$ALQ101 %in% 2 & a$ALQ110 %in% 2] <- 0
    }
    # lifetime abstainer (third comparison for heavy drinking): fewer than 12 drinks in any year
    # and in the lifetime (1999 to 2016: ALQ100, ALD100 or ALQ101 = 2 and ALQ110 = 2); 2017 to 2018: never had a
    # drink (ALQ111 = 2), a stricter question
    y12 <- a[[intersect(c("ALQ100", "ALD100", "ALQ101"), names(a))[1] %||% "ALQ111"]]
    abst <- if ("ALQ111" %in% names(a)) as.numeric(a$ALQ111 %in% 2) else as.numeric(y12 %in% 2 & a$ALQ110 %in% 2)
    abst[is.na(y12) & !("ALQ111" %in% names(a))] <- NA
    d <- d %>% left_join(data.frame(SEQN = a$SEQN, dpw = as.numeric(dpw), abstainer = abst), by = "SEQN")
  } else { d$dpw <- NA; d$abstainer <- NA }
  u <- read_nh(cy, "DUQ")
  if (!is.null(u) && "DUQ200" %in% names(u)) {
    can <- ifelse(u$DUQ200 %in% 2, 0, ifelse(u$DUQ200 %in% 1, if ("DUQ230" %in% names(u)) as.numeric(!is.na(u$DUQ230) & u$DUQ230 >= 1 & u$DUQ230 <= 30) else NA, NA))
    d <- d %>% left_join(data.frame(SEQN = u$SEQN, can = can), by = "SEQN")
  } else d$can <- NA
  p <- read_nh(cy, "PAQ")
  if (!is.null(p) && "PAQ605" %in% names(p)) {
    comp <- function(qv, dd, mn, f = 1) ifelse(p[[qv]] %in% 2, 0, ifelse(p[[qv]] %in% 1, ifelse(p[[dd]] < 8, p[[dd]], NA) * ifelse(p[[mn]] < 1000, p[[mn]], NA) * f, NA))
    modeq <- comp("PAQ605", "PAQ610", "PAD615", 2) + comp("PAQ620", "PAQ625", "PAD630") + comp("PAQ635", "PAQ640", "PAD645") + comp("PAQ650", "PAQ655", "PAD660", 2) + comp("PAQ665", "PAQ670", "PAD675")
    d <- d %>% left_join(data.frame(SEQN = p$SEQN, modeq = modeq), by = "SEQN")
  } else d$modeq <- NA
  sl <- read_nh(cy, "SLQ")
  if (!is.null(sl)) { v <- if ("SLD012" %in% names(sl)) sl$SLD012 else sl$SLD010H; d <- d %>% left_join(data.frame(SEQN = sl$SEQN, sleep = ifelse(v < 25, v, NA)), by = "SEQN") } else d$sleep <- NA
  q9 <- read_nh(cy, "DPQ")
  if (!is.null(q9)) { it <- sprintf("DPQ0%d0", 1:9); X <- as.matrix(q9[, it]); X[X > 3] <- NA
    d <- d %>% left_join(data.frame(SEQN = q9$SEQN, phq9 = ifelse(rowSums(!is.na(X)) == 9, rowSums(X), NA)), by = "SEQN") } else d$phq9 <- NA
  f <- read_nh(cy, "FSQ"); d$FSDHH <- NA
  if (!is.null(f) && "FSDHH" %in% names(f)) d$FSDHH <- f$FSDHH[match(d$SEQN, f$SEQN)]
  h <- read_nh(cy, "HIQ"); hv <- if ("HIQ011" %in% names(h)) h$HIQ011 else h$HID010
  d$ins <- hv[match(d$SEQN, h$SEQN)]
  # dietary supplements (2011 to 2016)
  ds <- read_nh(cy, "DSQTOT")
  if (!is.null(ds)) d <- d %>% left_join(data.frame(SEQN = ds$SEQN, anysup = as.integer(ds$DSD010 %in% 1),
      fasup = as.integer(!is.na(ds$DSQTFA) & ds$DSQTFA > 0), vdsup = as.integer(!is.na(ds$DSQTVD) & ds$DSQTVD > 0)), by = "SEQN")
  rows[[cy]] <- d
}
C <- bind_rows(rows)

# laboratory covariates found by variable name in any file of the cycle
labs <- c(LBXCOT = "LBXCOT", URXUCR = "URXUCR", LBXCRP = "LBXCRP", LBXHSCRP = "LBXHSCRP", LBXLYPCT = "LBXLYPCT",
          LBDRFOSI = "LBDRFOSI", LBXSF2SI = "LBXSF2SI", LBXSF3SI = "LBXSF3SI", LBXSF4SI = "LBXSF4SI", LBXSF5SI = "LBXSF5SI",
          LBXSF6SI = "LBXSF6SI", LBDFOTSI = "LBDFOTSI", LBXVD2MS = "LBXVD2MS", LBXVD3MS = "LBXVD3MS", LBXVE3MS = "LBXVE3MS")
for (v in names(labs)) { msg("Laboratory covariate", v); x <- get_var(labs[[v]]); C[[v]] <- if (is.null(x)) NA else x$value[match(C$SEQN, x$SEQN)] }

# mortality linkage (fixed width layout of the 2019 public use files)
lmf <- do.call(rbind, lapply(CYCLES, function(cy) {
  f <- file.path(DIR$mortality, sprintf("NHANES_%s_MORT_2019_PUBLIC.dat", sub("-", "_", cy)))
  x <- readLines(f); num <- function(a, b) suppressWarnings(as.numeric(trimws(substr(x, a, b))))
  data.frame(SEQN = num(1, 6), ELIGSTAT = num(15, 15), MORTSTAT = num(16, 16), UCOD = num(17, 19), PERMTH_INT = num(43, 45), PERMTH_EXM = num(46, 48))
}))
C <- C %>% left_join(lmf, by = "SEQN")
save_der(C, "covariates")
msg("Covariates saved:", nrow(C), "participants; deaths among linkage eligible:", sum(C$MORTSTAT %in% 1 & C$ELIGSTAT %in% 1))
