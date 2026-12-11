# =============================================================================
# 52_knhanes_meno.R
# Menopause in KNHANES.
# Status coding is year dependent:
#   2010 to 2013 (hn10 to hn13): menstruating LW_ms = 2; natural menopause LW_mp = 3;
#                                surgical menopause LW_mp = 4
#   2014 to 2020:                menstruating LW_ms = 2; natural menopause LW_ms = 5;
#                                surgical menopause LW_ms = 6
# KNHANES PCA: cell means of the 12 raw biomarkers by sex and
# single year of age, weighted by the examination weight normalised to sum to 1
# within each survey year; PCA centred and scaled. Individual position = projection
# on PC1, signed so that higher = closer to males. Young adult sex gap = absolute
# difference of male and female mean PC1 of the cell means at ages 30 to 40.
# Females 40 to 60 with a status; design: PSU and strata within survey year.
# Output: output/results/knhanes_meno.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
K <- load_der("knhanes")
KV <- c("he_alt", "he_ast", "he_bplt", "he_bun", "he_chol", "he_crea", "he_hb", "he_hba1c", "he_hct", "he_rbc", "he_tg", "he_wbc")
K <- K %>% group_by(year) %>% mutate(wf = w / sum(w)) %>% ungroup() %>% as.data.frame()
early <- K$year %in% 2010:2013
K$status <- dplyr::case_when(
  early & K$lw_ms %in% 2 ~ "Menstruating", early & K$lw_mp %in% 3 ~ "Natural menopause", early & K$lw_mp %in% 4 ~ "Surgical menopause",
  K$year >= 2014 & K$lw_ms %in% 2 ~ "Menstruating", K$year >= 2014 & K$lw_ms %in% 5 ~ "Natural menopause", K$year >= 2014 & K$lw_ms %in% 6 ~ "Surgical menopause",
  TRUE ~ NA_character_)
K$sexl <- ifelse(K$sex == 1, "Male", "Female")
M <- K %>% group_by(sexl, age) %>% summarise(across(all_of(KV), ~ weighted.mean(.x, wf)), .groups = "drop") %>% arrange(sexl, age)
p <- prcomp(M[, KV], scale. = TRUE); S <- data.frame(sex = M$sexl, age = M$age, PC1 = p$x[, 1], PC2 = p$x[, 2])
d30 <- mean(S$PC1[S$sex == "Male" & S$age %in% 30:40]) - mean(S$PC1[S$sex == "Female" & S$age %in% 30:40])
sg <- sign(d30); gapK <- abs(d30)
K$toMale <- sg * (scale(as.matrix(K[, KV]), p$center, p$scale) %*% p$rotation[, 1])[, 1]
A <- K %>% filter(sex == 2, age >= 40, age <= 60, !is.na(status)) %>%
  mutate(status = factor(status, c("Menstruating", "Natural menopause", "Surgical menopause")), psu2 = paste(year, psu), str2 = paste(year, kstrata))
d <- svydesign(ids = ~psu2, strata = ~str2, weights = ~wf, nest = TRUE, data = A)
m <- svyglm(toMale ~ status + ns(age, 3), design = d); cf <- summary(m)$coefficients
shift <- data.frame(status = c("Natural menopause", "Surgical menopause"), est = 100 * cf[c("statusNatural menopause", "statusSurgical menopause"), 1] / gapK,
                    se = 100 * cf[c("statusNatural menopause", "statusSurgical menopause"), 2] / gapK)
prev <- K %>% filter(sex == 2, age >= 30, age <= 70, !is.na(status)) %>% group_by(age) %>% summarise(prev = 100 * weighted.mean(status != "Menstruating", wf), n = n())
bins <- A %>% mutate(ab = cut(age, seq(39, 61, 2))) %>% group_by(status, ab) %>% filter(n() >= 15) %>%
  summarise(a = weighted.mean(age, wf), mu = 100 * weighted.mean(toMale, wf) / gapK, se = 100 * sqrt(sum((wf / sum(wf))^2 * (toMale - weighted.mean(toMale, wf))^2)) / gapK)
# NHANES minus KNHANES on the 12 shared biomarkers (independent surveys: SE of the difference = sqrt(se1^2 + se2^2)).
# Note: KNHANES surgical menopause and NHANES hysterectomy are not equivalent categories.
N12 <- load_res("knhanes_compare")$nhanes12_menopause$shift
diffs <- data.frame(status = c("Natural menopause", "Surgical menopause (KNHANES) versus hysterectomy (NHANES)"), est = N12$est - shift$est, se = sqrt(N12$se^2 + shift$se^2))
diffs$lo <- diffs$est - 1.96 * diffs$se; diffs$hi <- diffs$est + 1.96 * diffs$se
invariant(nrow(A) == 11981, "KNHANES menopause sample 11,981 females aged 40 to 60")
save_res(list(gap = gapK, n = nrow(A), n_status = table(A$status), prevalence = prev, shift = shift, status_bins = bins, nhanes_minus_knhanes = diffs), "knhanes_meno")
msg(sprintf("KNHANES menopause: n %d, gap %.2f, natural %.1f%% (SE %.1f), surgical %.1f%% (SE %.1f)", nrow(A), gapK, shift$est[1], shift$se[1], shift$est[2], shift$se[2]))
