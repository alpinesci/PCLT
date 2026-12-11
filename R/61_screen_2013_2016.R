# =============================================================================
# 61_screen_2013_2016.R
# The original exposure screen on the 54 biomarker panel, NHANES 2013 to 2016
# (Supplementary Information).
# Discovery 2013 to 2014, replication 2015 to 2016; FDR 5% within tier in discovery;
# replication same direction and p below 0.05; life stage heterogeneity at the
# original 2013 to 2016 boundaries (17, 43, 55, 68).
# Tier 2 list: regenerated from the recorded eligibility rules (laboratory analytes with a
# limit of detection flag, measured in both cycles, detected in at least 50% in both
# cycles, at least 1,000 participants per cycle, plus the four PFOA and PFOS isomers)
# and checked against the list used in the original screen
# (inst/dependencies/screen2013_tier2_analytes_exported.csv), which is used here.
# Output: output/results/screen2013.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
C16 <- CYCLES[8:9]; idx <- load_der("header_index"); PD <- load_der("panel54_data"); D <- PD$D; v <- PD$v; p <- PD$p; C0 <- PD$C0
EXP <- read.csv(P("inst", "dependencies", "screen2013_tier2_analytes_exported.csv"))

# ---- regenerate the Tier 2 list from the recorded eligibility rules ----
# Recorded rules: measured in both cycles; detected in at least 50% in each cycle; at least 1,000 participants per
# cycle; plus the four PFOA and PFOS isomers. Further rules that reproduce the original list:
# counts and detection computed within the 54 biomarker cohort; outcome biomarkers (the 54 panel), Tier 1 cotinine
# and nutritional analytes (5-methyltetrahydrofolate, total vitamin D) excluded. The detection flag is the first
# LC variable among the three columns following the analyte (NHANES flag names do not always follow one pattern).
COH <- D$SEQN; I16 <- idx[idx$cycle %in% C16, ]
flag_of <- function(x) { out <- c(); for (f in unique(I16$path[I16$var == x])) { cols <- I16$var[I16$path == f]; j <- match(x, cols); nxt <- cols[(j + 1):min(j + 3, length(cols))]
  nx <- nxt[grepl("^(LB|UR)D", nxt) & grepl("LC$|L$", nxt) & !grepl("^(LBX|URX)", nxt)][1]; if (!is.na(nx)) out <- c(out, nx) }; unique(out) }
cand <- setdiff(sort(unique(I16$var[grepl("^(LBX|URX)", I16$var)])), c(CORE, unlist(ALIAS)))
fl <- sapply(cand, function(x) paste(flag_of(x), collapse = ",")); cand <- cand[fl != ""]
inv <- do.call(rbind, lapply(cand, function(x) { r <- get_var(x, C16); if (is.null(r)) return(NULL); r <- r[r$SEQN %in% COH, ]; f <- strsplit(fl[[x]], ",")[[1]][1]
  dets <- sapply(C16, function(cy) { fs <- unique(I16$path[I16$cycle == cy & I16$var == x & I16$path %in% I16$path[I16$var == f]]); if (!length(fs)) return(NA)
    d <- as.data.frame(zap_labels(read_xpt(fs[1], col_select = all_of(c("SEQN", x, f))))); d <- d[!is.na(d[[x]]) & d$SEQN %in% COH, ]; mean(d[[f]] < 0.5) })
  data.frame(var = x, cycle = C16, n = as.vector(table(factor(r$cycle, levels = C16))), det = dets) }))
reg <- inv %>% group_by(var) %>% filter(all(n >= 1000), all(!is.na(det)), all(det >= 0.5)) %>% distinct(var) %>% pull(var)
regen <- sort(c(setdiff(reg, c(v, "LBXCOT", "LBXSF1SI", "LBXVIDMS")), "LBXNFOA", "LBXBFOA", "LBXNFOS", "LBXMFOS")); exported <- sort(EXP$var)
list_check <- list(regenerated = regen, exported = exported, only_regenerated = setdiff(regen, exported), only_exported = setdiff(exported, regen), inventory = inv)
msg("Tier 2 list: regenerated", length(regen), "| exported", length(exported), "| only regenerated:", paste(list_check$only_regenerated, collapse = ", "), "| only exported:", paste(list_check$only_exported, collapse = ", "))
KNOWN <- c("LBXVCF", "URXHEM")   # borderline detection (51% to 58%); not in the original list
invariant(length(list_check$only_exported) == 0 && setequal(list_check$only_regenerated, KNOWN), "regenerated 2013 to 2016 list equals the exported original list apart from the two documented borderline analytes")
# ---- outcomes (original definitions) ----
C0$n <- as.vector(table(factor(D$cell, levels = PD$cells)))
grid <- lapply(c(Female = "Female", Male = "Male"), function(s) { d <- C0[C0$sex == s, ]; a <- 12:79
  data.frame(age = a, g1 = predict(loess(PC1 ~ age, d, weights = n, span = .5), data.frame(age = a)), g2 = predict(loess(PC2 ~ age, d, weights = n, span = .5), data.frame(age = a))) })
Xm <- as.matrix(D[, v]); Z <- scale(Xm, p$center, p$scale) %*% p$rotation[, 1:2]
g1 <- mapply(function(s, a) grid[[s]]$g1[a - 11], D$sex, D$RIDAGEYR); g2 <- mapply(function(s, a) grid[[s]]$g2[a - 11], D$sex, D$RIDAGEYR)
sgy <- sign(coef(lm(PC2 ~ age, C0))[2]); sgm <- sign(mean(C0$PC1[C0$sex == "Male"]) - mean(C0$PC1[C0$sex == "Female"]))
r2 <- sgy * (Z[, 2] - g2); r1 <- (Z[, 1] - g1) * ifelse(D$sex == "Female", sgm, -sgm); D$y_age <- r2 / sd(r2); D$y_sex <- r1 / sd(r1)
Zs <- scale(Xm); S <- cov.wt(Zs, wt = D$WTMEC2YR / sum(D$WTMEC2YR)); e <- eigen(S$cov, symmetric = TRUE); Si <- e$vectors %*% diag(1 / e$values) %*% t(e$vectors)
dz <- sweep(Zs, 2, S$center); full <- log(rowSums((dz %*% Si) * dz)); D$y_dys <- (full - mean(full)) / sd(full)
D$cycle <- ifelse(D$SEQN < 83732, "H", "I"); D$phase <- cut(D$RIDAGEYR, c(11, 17, 43, 55, 68, 79), labels = c("EarlyAdolescence", "SexualDivergence", "SexualConvergence", "LateAdulthood", "AdvancedAging"))
D$sex <- factor(D$sex, c("Male", "Female"))

# ---- covariates and Tier 1 exposures (original definitions) ----
both <- function(base, cols) do.call(rbind, lapply(C16, function(cy) { d <- read_nh(cy, base); if (is.null(d)) return(NULL); d[, intersect(c("SEQN", cols), names(d)), drop = FALSE] }))
na <- function(x, bad = c(7, 9, 77, 99, 777, 999, 7777, 9999, 77777, 99999)) ifelse(x %in% bad, NA, x)
mins <- function(q, days, mn) ifelse(q %in% 2, 0, ifelse(q %in% 1, na(days) * na(mn), NA))
B <- both("BMX", c("BMXBMI", "BMDBMIC")); Q <- both("DPQ", paste0("DPQ0", 1:9, "0")); Qm <- as.matrix(Q[, -1]); Qm[Qm %in% c(7, 9)] <- NA; Q$phq9 <- ifelse(rowSums(is.na(Qm)) == 0, rowSums(Qm), NA)
slq <- rbind(read_nh(C16[1], "SLQ")[, c("SEQN", "SLD010H")] %>% rename(sleep = SLD010H), read_nh(C16[2], "SLQ")[, c("SEQN", "SLD012")] %>% rename(sleep = SLD012))
D <- D %>% left_join(both("DEMO", c("RIDRETH3", "INDFMPIR", "DMDEDUC2")), by = "SEQN") %>% left_join(B, by = "SEQN") %>% left_join(Q[, c("SEQN", "phq9")], by = "SEQN") %>%
  left_join(both("COT", "LBXCOT"), by = "SEQN") %>% left_join(both("SMQ", c("SMQ020", "SMQ040")), by = "SEQN") %>% left_join(both("DUQ", c("DUQ200", "DUQ230")), by = "SEQN") %>%
  left_join(both("ALQ", c("ALQ101", "ALQ110", "ALQ120Q", "ALQ120U", "ALQ130")), by = "SEQN") %>%
  left_join(both("PAQ", c("PAQ605", "PAQ610", "PAD615", "PAQ620", "PAQ625", "PAD630", "PAQ635", "PAQ640", "PAD645", "PAQ650", "PAQ655", "PAD660", "PAQ665", "PAQ670", "PAD675")), by = "SEQN") %>%
  left_join(slq, by = "SEQN") %>% left_join(both("FSQ", "FSDHH"), by = "SEQN") %>% left_join(both("HIQ", "HIQ011"), by = "SEQN") %>%
  mutate(obese = ifelse(RIDAGEYR >= 20, ifelse(is.na(BMXBMI), NA, BMXBMI >= 30), ifelse(is.na(BMDBMIC), NA, BMDBMIC == 4)),
         race = factor(RIDRETH3), pir_cat = addNA(cut(INDFMPIR, quantile(INDFMPIR, 0:5 / 5, na.rm = TRUE), include.lowest = TRUE)),
         edu_cat = factor(ifelse(RIDAGEYR < 20, "under20", ifelse(DMDEDUC2 %in% 1:2, "lt_hs", ifelse(DMDEDUC2 %in% 3, "hs", ifelse(DMDEDUC2 %in% 4:5, "gt_hs", "missing"))))),
         t1_cot_active = ifelse(is.na(LBXCOT), NA, as.numeric(LBXCOT >= 10)), t1_cot_active3 = ifelse(is.na(LBXCOT), NA, as.numeric(LBXCOT >= 3)),
         t1_smoke_current = ifelse(RIDAGEYR < 18, NA, ifelse(SMQ020 %in% 2, 0, ifelse(SMQ020 %in% 1 & SMQ040 %in% 1:2, 1, ifelse(SMQ020 %in% 1 & SMQ040 %in% 3, 0, NA)))),
         t1_cannabis_month = ifelse(DUQ200 %in% 2, 0, ifelse(DUQ200 %in% 1, ifelse(!is.na(na(DUQ230)) & na(DUQ230) >= 1 & na(DUQ230) <= 30, 1, 0), NA)),
         freq_wk = case_when(ALQ120U %in% 1 ~ na(ALQ120Q), ALQ120U %in% 2 ~ na(ALQ120Q) * 12 / 52, ALQ120U %in% 3 ~ na(ALQ120Q) / 52, ALQ120Q %in% 0 ~ 0, TRUE ~ NA_real_),
         drinks_wk = freq_wk * na(ALQ130),
         t1_heavy_drink = ifelse(ALQ101 %in% 2 | ALQ110 %in% 2 | ALQ120Q %in% 0, 0, ifelse(is.na(drinks_wk), NA, as.numeric(drinks_wk > ifelse(sex == "Male", 14, 7)))),
         modeq = 2 * mins(PAQ605, PAQ610, PAD615) + mins(PAQ620, PAQ625, PAD630) + mins(PAQ635, PAQ640, PAD645) + 2 * mins(PAQ650, PAQ655, PAD660) + mins(PAQ665, PAQ670, PAD675),
         t1_inactive = ifelse(is.na(modeq), NA, as.numeric(modeq < ifelse(RIDAGEYR < 18, 420, 150))), sleep = na(sleep, c(77, 99)),
         t1_sleep_short = ifelse(is.na(sleep), NA, as.numeric(sleep < 6)), t1_sleep_long = ifelse(is.na(sleep), NA, as.numeric(sleep > 9)),
         t1_obesity = ifelse(is.na(obese), NA, as.numeric(obese)), t1_phq_per5 = phq9 / 5, t1_phq10 = ifelse(is.na(phq9), NA, as.numeric(phq9 >= 10)),
         t1_low_income = -INDFMPIR / sd(INDFMPIR, na.rm = TRUE), t1_low_edu = ifelse(RIDAGEYR < 20, NA, ifelse(DMDEDUC2 %in% 1:2, 1, ifelse(DMDEDUC2 %in% 3:5, 0, NA))),
         t1_food_insecure = ifelse(FSDHH %in% 1:2, 0, ifelse(FSDHH %in% 3:4, 1, NA)), t1_uninsured = ifelse(HIQ011 %in% 1, 0, ifelse(HIQ011 %in% 2, 1, NA)))
D$t1_sleep_short[D$t1_sleep_long %in% 1] <- NA; D$t1_sleep_long[D$t1_sleep_short %in% 1] <- NA
# ---- Tier 2 values with each file's weight (original approach) ----
D <- D %>% left_join(both("ALB_CR", "URXUCR"), by = "SEQN") %>% mutate(log_ucr = log(URXUCR))
T2 <- EXP
for (f in setdiff(unique(T2$file), "PFOA")) { vars <- T2$var[T2$file == f]
  d <- do.call(rbind, lapply(C16, function(cy) { x <- read_nh(cy, f); if (is.null(x)) return(NULL); wc <- grep("^WT", names(x), value = TRUE)[1]
    x <- x[, c("SEQN", wc, intersect(vars, names(x)))]; names(x)[2] <- paste0("w_", f); for (vv in setdiff(vars, names(x))) x[[vv]] <- NA; x[, c("SEQN", paste0("w_", f), vars)] }))
  D <- D %>% left_join(d, by = "SEQN") }
ss <- read_nh(C16[1], "SSPFAS") %>% transmute(SEQN, w_PFOA = WTSSBH2Y, LBXNFOA = SSNPFOA, LBXBFOA = SSBPFOA, LBXNFOS = SSNPFOS, LBXMFOS = SSMPFOS)
pi <- read_nh(C16[2], "PFAS") %>% transmute(SEQN, w_PFOA = WTSB2YR, LBXNFOA, LBXBFOA, LBXNFOS, LBXMFOS)
D <- D %>% left_join(rbind(ss, pi), by = "SEQN")

# ---- screen (original 101_u6_screen.R) ----
dom <- c(t1_cot_active = "Behavioural", t1_smoke_current = "Behavioural", t1_cannabis_month = "Behavioural", t1_heavy_drink = "Behavioural", t1_inactive = "Behavioural",
         t1_sleep_short = "Behavioural", t1_sleep_long = "Behavioural", t1_obesity = "Behavioural", t1_phq_per5 = "Mental health", t1_phq10 = "Mental health",
         t1_low_income = "Social", t1_low_edu = "Social", t1_food_insecure = "Social", t1_uninsured = "Social")
covs <- list(Behavioural = "ns(RIDAGEYR,3) + sex + race + pir_cat + edu_cat", Environmental = "ns(RIDAGEYR,3) + sex + race + pir_cat + edu_cat",
             `Mental health` = "ns(RIDAGEYR,3) + sex + pir_cat + edu_cat", Social = "ns(RIDAGEYR,3) + sex + race")
fit1 <- function(dat, x, y, domain, wvar, extra = "") {
  dat <- dat[!is.na(dat[[x]]) & !is.na(dat[[wvar]]) & dat[[wvar]] > 0, ]; if (nrow(dat) < 200) return(NULL)
  dat$w <- dat[[wvar]]; dat$x <- dat[[x]]; ds <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w, nest = TRUE, data = dat); cv <- paste(covs[[domain]], extra)
  m <- svyglm(as.formula(paste(y, "~ x +", cv)), design = ds); se <- sqrt(diag(vcov(m)))["x"]; b <- coef(m)["x"]
  ok <- names(which(tapply(dat$x, dat$phase, function(z) length(z) >= 30 && sd(z) > 0)))
  dp <- subset(ds, phase %in% ok); dp$variables$phase <- droplevels(dp$variables$phase); pint <- NA
  if (length(ok) >= 2) { mi <- svyglm(as.formula(paste(y, "~ x*phase +", cv)), design = dp); pint <- tryCatch(regTermTest(mi, ~x:phase, df = Inf)$p, error = function(e) NA) }
  data.frame(n = nrow(dat), est = unname(b), lo = unname(b - 1.959964 * se), hi = unname(b + 1.959964 * se), p = unname(2 * pnorm(-abs(b / se))), p_int = as.numeric(pint)) }
run <- function(cy, y) { out <- list()
  for (x in names(dom)) { r <- fit1(D[D$cycle == cy, ], x, y, dom[[x]], "WTMEC2YR"); if (!is.null(r)) out[[x]] <- cbind(x = x, tier = "1", domain = dom[[x]], r) }
  for (i in seq_len(nrow(T2))) { vv <- T2$var[i]; d <- D[D$cycle == cy, ]; lv <- log(d[[vv]]); lv[!is.finite(lv)] <- NA; d$xz <- (lv - mean(lv, na.rm = TRUE)) / sd(lv, na.rm = TRUE)
    r <- fit1(d, "xz", y, "Environmental", T2$weight[i], if (T2$urinary[i]) "+ log_ucr" else ""); if (!is.null(r)) out[[vv]] <- cbind(x = vv, tier = "2", domain = T2$file[i], r) }
  do.call(rbind, out) }
# fits saved per outcome so that an interrupted run resumes
cdir <- file.path(DIR$results, "chunks_screen2013"); dir.create(cdir, showWarnings = FALSE)
MAXC <- as.integer(Sys.getenv("PCLT_MAX_CHUNKS", unset = "0")); NEWC <- 0
summ <- function(H, I) H %>% left_join(I %>% dplyr::select(x, nI = n, estI = est, loI = lo, hiI = hi, pI = p, pintI = p_int), by = "x") %>%
  rename(nH = n, estH = est, loH = lo, hiH = hi, pH = p, pintH = p_int) %>% group_by(tier) %>% mutate(qH = p.adjust(pH, "BH")) %>% ungroup() %>%
  mutate(disc = qH < 0.05, repl = disc & sign(estI) == sign(estH) & pI < 0.05) %>% as.data.frame()
# sensitivity analytes: the two borderline analytes found by the regeneration, with their files and weights
SENS <- data.frame(file = c("VOCWB", "UVOC"), var = c("LBXVCF", "URXHEM"), weight = c("w_VOCWBs", "w_UVOCs"), urinary = c(FALSE, TRUE))
for (i in 1:2) { f <- SENS$file[i]; vv <- SENS$var[i]
  d <- do.call(rbind, lapply(C16, function(cy) { x <- read_nh(cy, f); wc <- grep("^WT", names(x), value = TRUE)[1]; x <- x[, c("SEQN", wc, vv)]; names(x)[2] <- SENS$weight[i]; x }))
  D <- D %>% left_join(d, by = "SEQN") }
tabs <- list(); sens <- list()
for (y in c("y_age", "y_sex", "y_dys")) { fn <- file.path(cdir, paste0(y, ".rds"))
  if (!file.exists(fn)) { if (MAXC > 0 && NEWC >= MAXC) { msg("Chunk limit reached; rerun to continue"); quit(save = "no", status = 3) }; NEWC <- NEWC + 1
    msg("Screen 2013 to 2016:", y); T2s <- T2; H <- run("H", y); I <- run("I", y)
    T2 <- SENS; Hs <- run("H", y); Is <- run("I", y); T2 <- T2s; saveRDS(list(H = H, I = I, Hs = Hs, Is = Is), fn) }
  r <- readRDS(fn); tabs[[y]] <- summ(r$H, r$I); sens[[y]] <- summ(rbind(r$H, r$Hs[r$Hs$tier == "2", ]), rbind(r$I, r$Is[r$Is$tier == "2", ])) }
save_res(list(list_check = list_check, tables = tabs, sensitivity = sens, n = nrow(D)), "screen2013")
msg("Replicated:", paste(sapply(tabs, function(t) sum(t$repl, na.rm = TRUE)), collapse = ", "))
