# =============================================================================
# 51_knhanes_compare.R
# Reproducibility of the trajectory in KNHANES on the 12 shared biomarkers.
# Each dataset's own PCA on weighted age and sex means (12 to 79); NHANES pooled
# 1999 to 2018 with biomarkers standardised within cycle. KNHANES primary: as in the
# original analysis (no within year standardisation); sensitivity: standardised
# within survey year. Procrustes r overall (permutation p, 999, seed 1) and by sex;
# Spearman agreement of PC1 and PC2 by sex; boundaries of the male and female
# distance (BIC and 3 boundary fit); loadings; rotated KNHANES coordinates (figure);
# menopause shift in pooled NHANES on the same 12 biomarkers (like for like with KNHANES).
# Output: output/results/knhanes_compare.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
K <- load_der("knhanes"); D <- load_der("analysis")$D
KV <- c("he_alt", "he_ast", "he_bplt", "he_bun", "he_chol", "he_crea", "he_hb", "he_hba1c", "he_hct", "he_rbc", "he_tg", "he_wbc")
NV <- c("LBXSATSI", "LBXSASSI", "LBXPLTSI", "LBDSBUSI", "LBDSCHSI", "LBDSCRSI", "LBXHGB", "LBXGH", "LBXHCT", "LBXRBCSI", "LBDSTRSI", "LBXWBCSI")
NAMES <- c("ALT", "AST", "Platelets", "Urea", "Cholesterol", "Creatinine", "Haemoglobin", "HbA1c", "Haematocrit", "Red cells", "Triglycerides", "White cells")
cm <- function(X, sex, age, w) { g <- paste(sex, age); M <- rowsum(X * w, g) / as.vector(rowsum(w, g)); k <- do.call(rbind, strsplit(rownames(M), " ")); list(M = M, sex = k[, 1], age = as.numeric(k[, 2])) }
traj <- function(C) { p <- prcomp(C$M, scale. = TRUE); ve <- p$sdev^2 / sum(p$sdev^2); x <- p$x[, 1:2]; r <- p$rotation[, 1:2]
  if (cor(x[, 2], C$age) < 0) { x[, 2] <- -x[, 2]; r[, 2] <- -r[, 2] }
  if (mean(x[C$sex == "Male", 1]) < mean(x[C$sex != "Male", 1])) { x[, 1] <- -x[, 1]; r[, 1] <- -r[, 1] }
  list(T = data.frame(sex = ifelse(C$sex == "Male", "M", "F"), age = C$age, PC1 = x[, 1], PC2 = x[, 2]), ve = ve[1:2], load = r) }
bps <- function(tr) { T <- tr$T; m <- T[T$sex == "M", ]; f <- T[T$sex == "F", ]; m <- m[order(m$age), ]; f <- f[order(f$age), ]
  d <- data.frame(age = m$age, d = sqrt(tr$ve[1] * (m$PC1 - f$PC1)^2 + tr$ve[2] * (m$PC2 - f$PC2)^2)); l <- lm(d ~ age, d)
  b <- seg_bic(l, 1:6); k <- which.min(b)
  list(k = k, bic_fit = seg_psi(seg_best(l, k), k), b3 = seg_psi(seg_best(l, 3, c(17, 44, 55)), 3)) }
compare <- function(TN, TK) { a <- merge(TN$T, TK$T, by = c("sex", "age"), suffixes = c(".n", ".k")); set.seed(1)
  pr <- protest(a[, c("PC1.n", "PC2.n")], a[, c("PC1.k", "PC2.k")], permutations = 999)
  rot <- procrustes(a[, c("PC1.n", "PC2.n")], a[, c("PC1.k", "PC2.k")], scale = TRUE)
  list(r = pr$t0, p = pr$signif, r_sex = sapply(c("F", "M"), function(s) protest(a[a$sex == s, c("PC1.n", "PC2.n")], a[a$sex == s, c("PC1.k", "PC2.k")], permutations = 0)$t0),
       spearman = sapply(c("F", "M"), function(s) c(PC1 = cor(a$PC1.n[a$sex == s], a$PC1.k[a$sex == s], method = "spearman"), PC2 = cor(a$PC2.n[a$sex == s], a$PC2.k[a$sex == s], method = "spearman"))),
       boundaries_nhanes = bps(TN), boundaries_knhanes = bps(TK), ve = rbind(NHANES = TN$ve, KNHANES = TK$ve),
       overlay = data.frame(sex = a$sex, age = a$age, nPC1 = a$PC1.n, nPC2 = a$PC2.n, kPC1 = rot$Yrot[, 1], kPC2 = rot$Yrot[, 2])) }
XN <- std_within(as.matrix(D[, NV]), D$cycle, D$WTMEC2YR); TN <- traj(cm(XN, D$sex, D$age, D$WTMEC2YR / 10))
XK <- as.matrix(K[, KV]); sx <- ifelse(K$sex == 1, "Male", "Female")
TK <- traj(cm(XK, sx, K$age, K$wt)); TKs <- traj(cm(std_within(XK, K$year, K$wt), sx, K$age, K$wt))
primary <- compare(TN, TK); sens <- compare(TN, TKs)
loadings <- data.frame(biomarker = NAMES, NHANES_PC1 = TN$load[, 1], KNHANES_PC1 = TK$load[, 1], NHANES_PC2 = TN$load[, 2], KNHANES_PC2 = TK$load[, 2])
# Menopause on the 12 shared biomarkers in pooled NHANES (like for like with KNHANES, module 52): individual
# projection on the NHANES 12 biomarker PC1 (within cycle standardised), higher = closer to males; young adult
# sex gap at ages 30 to 40; females 40 to 60; same model as KNHANES (status and a natural spline of age, 3 df).
pN <- prcomp(cm(XN, D$sex, D$age, D$WTMEC2YR / 10)$M, scale. = TRUE); CN <- cm(XN, D$sex, D$age, D$WTMEC2YR / 10)
s1 <- sign(sum(pN$rotation[, 1] * TN$load[, 1])); pc1c <- s1 * pN$x[, 1]
d30 <- mean(pc1c[CN$sex == "Male" & CN$age %in% 30:40]) - mean(pc1c[CN$sex == "Female" & CN$age %in% 30:40]); gap12 <- abs(d30)
CVm <- load_der("covariates") %>% dplyr::select(SEQN, meno)
NM <- data.frame(SEQN = D$SEQN, age = D$age, sex = D$sex, w = D$WTMEC2YR / 10, psu = D$psu, strat = D$strat, toMale = sign(d30) * s1 * (scale(XN, pN$center, pN$scale) %*% pN$rotation[, 1])[, 1]) %>%
  inner_join(CVm, by = "SEQN") %>% filter(sex == "Female", age >= 40, age <= 60, meno %in% c("menstruating", "natural", "hysterectomy")) %>%
  mutate(status = factor(c(menstruating = "Menstruating", natural = "Natural menopause", hysterectomy = "Hysterectomy")[meno], c("Menstruating", "Natural menopause", "Hysterectomy")))
mm <- svyglm(toMale ~ status + ns(age, 3), design = svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~w, data = NM)); cf <- summary(mm)$coefficients
meno12 <- list(gap = gap12, n = nrow(NM), shift = data.frame(status = c("Natural menopause", "Hysterectomy"), est = 100 * cf[c("statusNatural menopause", "statusHysterectomy"), 1] / gap12,
                                                       se = 100 * cf[c("statusNatural menopause", "statusHysterectomy"), 2] / gap12))
invariant(nrow(K) == 70599, "KNHANES 70,599 participants")
save_res(list(n = nrow(K), primary = primary, within_year = sens, loadings = loadings, nhanes12_menopause = meno12), "knhanes_compare")
msg(sprintf("Procrustes r %.3f (p %.3f), females %.3f, males %.3f", primary$r, primary$p, primary$r_sex[1], primary$r_sex[2]))
