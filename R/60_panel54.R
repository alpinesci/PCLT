# =============================================================================
# 60_panel54.R
# Supplementary analysis on the 54 biomarker panel, NHANES 2013 to 2016 (the only
# cycles with sex hormones, folate forms and vitamin D). Segmented fits use
# seg_best(), as everywhere in the pipeline.
#  - cohort: complete on the 54 biomarkers, ages 12 to 79
#  - reference PCA on weighted age and sex means of the raw biomarkers (not
#    standardised within cycle); unweighted male and female distance;
#    BIC selection of breakpoints (1 to 6) and the 4 breakpoint fit
#  - drivers at the original boundaries (17, 43, 55, 68), 300 bootstraps (seed 5)
#  - menopause A1 to A3 (sex gap at ages 30 to 40)
# Short biomarker names (for figures) are in BM54_NAMES.
# Output: output/results/panel54.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
lab <- read.csv(P("inst", "dependencies", "dependency_curated_vars_laboratory_blood.csv")); v <- lab$name
cond <- read.csv(P("inst", "dependencies", "dependency_chronic_conditions.csv")); ccols <- cond$nhanes_col[cond$chronic_condition_cdc == 1]
C16 <- CYCLES[8:9]
demo <- do.call(rbind, lapply(C16, function(cy) read_nh(cy, "DEMO")[, c("SEQN", "RIDAGEYR", "RIAGENDR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA")]))
D <- demo; for (x in v) { r <- get_var(x, C16); D[[x]] <- r$value[match(D$SEQN, r$SEQN)] }
D <- D[complete.cases(D[, c("RIDAGEYR", "RIAGENDR", "WTMEC2YR", v)]), ]
D$sex <- ifelse(D$RIAGENDR == 1, "Male", "Female")
dis <- do.call(rbind, lapply(C16, function(cy) { a <- read_nh(cy, "DIQ"); b <- read_nh(cy, "MCQ"); m <- merge(a[, c("SEQN", intersect(ccols, names(a)))], b[, c("SEQN", intersect(ccols, names(b)))], by = "SEQN", all = TRUE); m }))
dc <- dis[, -1]; dc[dc > 1] <- NA; dis$chronic <- ifelse(rowSums(dc, na.rm = TRUE) > 0, "chronic", "nonchronic")
D <- D %>% left_join(dis[, c("SEQN", "chronic")], by = "SEQN")
n_cohort <- nrow(D); D <- D[D$RIDAGEYR <= 79, ]
D$cell <- paste(D$sex, D$RIDAGEYR); cells <- sort(unique(D$cell)); cinfo <- data.frame(cell = cells, sex = sub(" .*", "", cells), age = as.numeric(sub(".* ", "", cells)))
Xm <- as.matrix(D[, v])
wmean <- function(idx) { w <- D$WTMEC2YR[idx]; g <- factor(D$cell[idx], levels = cells); r <- rowsum(Xm[idx, , drop = FALSE] * w, g) / as.vector(rowsum(w, g))
  o <- matrix(NA_real_, length(cells), ncol(Xm), dimnames = list(cells, colnames(Xm))); o[rownames(r), ] <- r; o }
M0 <- wmean(seq_len(nrow(D))); p <- prcomp(M0, scale. = TRUE); pv <- p$sdev^2 / sum(p$sdev^2)
C0 <- data.frame(cinfo, PC1 = p$x[, 1], PC2 = p$x[, 2])
m <- C0[C0$sex == "Male", ]; f <- C0[C0$sex == "Female", ]; d0 <- data.frame(age = m$age, dist = sqrt((m$PC1 - f$PC1)^2 + (m$PC2 - f$PC2)^2))
bic <- seg_bic(lm(dist ~ age, d0), 1:6); k0 <- which.min(bic)
psi4 <- seg_psi(seg_best(lm(dist ~ age, d0), 4, quantile(d0$age, (1:4) / 5)), 4); fk <- seg_best(lm(dist ~ age, d0), k0); psik <- seg_psi(fk, k0); d0$fit <- fitted(fk)
# drivers at the original boundaries
sdv <- apply(Xm, 2, sd); bps <- c(17, 43, 55, 68)
chg <- function(M) { out <- list(); for (s in c("Female", "Male")) for (b in bps) { a <- cinfo$sex == s & cinfo$age %in% (b + 1):(b + 5); z <- cinfo$sex == s & cinfo$age %in% (b - 4):b
  out[[paste(s, b)]] <- (colMeans(M[a, , drop = F]) - colMeans(M[z, , drop = F])) / sdv }; do.call(rbind, out) }
obs <- chg(M0); cellidx <- split(seq_len(nrow(D)), factor(D$cell, levels = cells)); set.seed(5)
bt <- replicate(300, chg(wmean(unlist(lapply(cellidx, function(i) i[sample.int(length(i), replace = TRUE)])))))
BM54_NAMES <- c(CORE_NAMES, LBXVD2MS = "25(OH)D2", LBXVD3MS = "25(OH)D3", LBXVE3MS = "epi-25(OH)D3", LBXSF3SI = "5-Formyl-THF", LBXSF5SI = "5,10-Methenyl-THF", LBXSCK = "Creatine kinase",
  LBXEST = "Estradiol", LBXSF2SI = "Folic acid", LBXSF6SI = "MeFox (folate oxidation product)", LBDRFOSI = "Red cell folate", LBDFOTSI = "Serum total folate", LBXSHBG = "SHBG", LBXTST = "Testosterone", LBXSF4SI = "Tetrahydrofolate")
drivers <- list(obs = obs, lo = apply(bt, 1:2, quantile, .025), hi = apply(bt, 1:2, quantile, .975), names = BM54_NAMES[v])
# menopause A1 to A3
Z <- scale(Xm, p$center, p$scale) %*% p$rotation[, 1:2]; mm <- mean(C0$PC1[C0$sex == "Male" & C0$age %in% 30:40]); fm <- mean(C0$PC1[C0$sex == "Female" & C0$age %in% 30:40])
sg <- sign(mm - fm); D$toMale <- sg * Z[, 1]; sgy <- sign(coef(lm(PC2 ~ age, C0))[2]); D$older2 <- sgy * Z[, 2]
R <- do.call(rbind, lapply(C16, function(cy) read_nh(cy, "RHQ")[, c("SEQN", "RHQ031", "RHD043", "RHQ060", "RHQ305", "RHQ540")]))
W <- D %>% filter(sex == "Female") %>% left_join(R, by = "SEQN") %>%
  mutate(status = case_when(RHQ031 == 1 ~ "Regular periods", RHD043 == 7 ~ "Natural menopause", RHD043 == 3 ~ "Hysterectomy", TRUE ~ NA_character_),
         status = factor(status, c("Regular periods", "Natural menopause", "Hysterectomy")), w = WTMEC2YR / 2)
des <- function(d) svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w, nest = TRUE, data = d)
co <- function(m, k) data.frame(term = k, est = coef(m)[k], lo = confint(m)[k, 1], hi = confint(m)[k, 2])
A <- W %>% filter(RIDAGEYR >= 40, RIDAGEYR <= 60, !is.na(status))
a1 <- rbind(cbind(outcome = "toMale", co(svyglm(toMale ~ status + ns(RIDAGEYR, 3), design = des(A)), c("statusNatural menopause", "statusHysterectomy"))),
            cbind(outcome = "older2", co(svyglm(older2 ~ status + ns(RIDAGEYR, 3), design = des(A)), c("statusNatural menopause", "statusHysterectomy"))))
B <- W %>% filter(status == "Natural menopause", RIDAGEYR >= 40, RIDAGEYR <= 65, !is.na(RHQ060), RHQ060 <= RIDAGEYR, RHQ060 >= 30) %>% mutate(ysm = RIDAGEYR - RHQ060)
m1 <- svyglm(toMale ~ ns(RIDAGEYR, 3) + ns(ysm, 3), design = des(B)); rs_p <- regTermTest(m1, ~ns(ysm, 3), method = "LRT")$p;   # Rao Scott test (secondary analysis)
 ml <- svyglm(toMale ~ ysm + RIDAGEYR, design = des(B))
a2 <- list(n = nrow(B), wald_p = regTermTest(m1, ~ns(ysm, 3))$p, rao_scott_p = rs_p, per5 = 5 * c(coef(ml)["ysm"], confint(ml)["ysm", ]))
Pm <- W %>% filter(RIDAGEYR >= 40, RIDAGEYR <= 65, status %in% c("Natural menopause", "Hysterectomy")) %>% mutate(oo = RHQ305 %in% 1, mht = RHQ540 %in% 1)
a3 <- rbind(co(svyglm(toMale ~ status + ns(RIDAGEYR, 3), design = des(Pm)), "statusHysterectomy"), co(svyglm(toMale ~ oo + ns(RIDAGEYR, 3), design = des(Pm)), "ooTRUE"),
            co(svyglm(toMale ~ mht + status + ns(RIDAGEYR, 3), design = des(Pm)), "mhtTRUE"))
save_der(list(D = D[, c("SEQN", "RIDAGEYR", "sex", "WTMEC2YR", "SDMVPSU", "SDMVSTRA", "cell", v)], v = v, p = p, C0 = C0, cells = cells), "panel54_data")
save_res(list(n = n_cohort, n_79 = nrow(D), pv = pv, C0 = C0, dist = d0, bic = bic, k0 = k0, psi_k0 = psik, psi4 = psi4, drivers = drivers, gap = abs(mm - fm),
              menopause = list(n_A1 = table(A$status), A1 = a1, A2 = a2, A3 = a3)), "panel54")
msg(sprintf("54 panel: n %d | BIC selects %d (%s) | gap %.2f", n_cohort, k0, paste(round(psik, 1), collapse = ", "), abs(mm - fm)))
