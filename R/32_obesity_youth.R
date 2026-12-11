# =============================================================================
# 32_obesity_youth.R
# Obesity across life stages including adolescence.
#  - youth (12 to 19): BMI for age at or above the CDC 2000 95th percentile (LMS
#    method, age in months at examination; reference values from the cdcanthro
#    package version 0.1.3, or cdc__ref__data.rda from cdcanthro_0.1.3.tar.gz at
#    commit 47a3a34 of github.com/CDC-DNPAO/CDCAnthro in data/cdcanthro/;
#    later versions renamed and restructured the reference data); adults: BMI 30 or more
#  - agreement with the NHANES youth BMI category (2011 to 2016)
#  - displacement by life stage (stage interaction), Early Adolescence by sex
#  - girls: adjustment for menarche reached and years since menarche, also
#    excluding girls without a reported age at menarche
#  - Early Adolescence cluster removal by sex (glycaemic and renal; red cell,
#    protein and inflammation; growth and maturation)
# Output: output/results/obesity_youth.rds ; output/derived/obesity_flag.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
if (requireNamespace("cdcanthro", quietly = TRUE)) utils::data("cdc__ref__data", package = "cdcanthro", envir = environment()) else load(P("data", "cdcanthro", "cdc__ref__data.rda"))
ref <- as.data.frame(cdc__ref__data)
D <- load_der("screen_data"); CV <- load_der("covariates"); ALT <- load_der("alt_outcomes")
D <- D %>% left_join(CV %>% dplyr::select(SEQN, agemos, BMDBMIC, RHQ010), by = "SEQN")
D$p95 <- NA
for (sx in 1:2) { r <- ref[ref$SEX == sx & !is.na(ref[["_LBMI1"]]), ]; r <- r[order(r[["_AGEMOS1"]]), ]
  i <- which(D$age <= 19 & !is.na(D$agemos) & ifelse(D$sex == "Male", 1, 2) == sx); am <- D$agemos[i] + 0.5
  Lm <- approx(r[["_AGEMOS1"]], r[["_LBMI1"]], am, rule = 2)$y; Mm <- approx(r[["_AGEMOS1"]], r[["_MBMI1"]], am, rule = 2)$y; Sm <- approx(r[["_AGEMOS1"]], r[["_SBMI1"]], am, rule = 2)$y
  D$p95[i] <- Mm * (1 + Lm * Sm * 1.645)^(1 / Lm) }
D$ob_youth <- ifelse(D$age <= 19 & !is.na(D$BMXBMI) & !is.na(D$p95), as.numeric(D$BMXBMI >= D$p95), NA)
D$obesity <- ifelse(D$age <= 19, D$ob_youth, D$t1_obesity)
v <- D[!is.na(D$ob_youth) & !is.na(D$BMDBMIC), ]
D$stage <- cut(D$age, STAGE_BOUNDS, labels = c("EA", "SD", "SC", "LA"))
des <- function(d) { d$ww <- d$WTMEC2YR / length(unique(d$cycle)); svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = d) }
ci <- function(m, k) { s <- summary(m)$coefficients; data.frame(term = k, est = s[k, 1], lo = s[k, 1] - 1.96 * s[k, 2], hi = s[k, 1] + 1.96 * s[k, 2]) }
CVS <- "ns(age,4)*sex + race + cyc + edu_c + inc_c"
d <- D[!is.na(D$obesity), ]; d$st <- d$stage
ms <- svyglm(as.formula(paste("disp ~ st + st:obesity +", CVS)), design = des(d)); stage <- ci(ms, grep(":obesity", names(coef(ms)), value = TRUE))
pint <- regTermTest(svyglm(as.formula(paste("disp ~ obesity*st +", CVS)), design = des(d)), ~obesity:st)$p
EA <- d[d$stage == "EA", ]; rhs <- "ns(age,3) + race + cyc + inc_c"
ea <- rbind(cbind(group = "both", ci(svyglm(as.formula("disp ~ obesity + ns(age,3)*sex + race + cyc + inc_c"), design = des(EA)), "obesity")),
            cbind(group = "Female", ci(svyglm(as.formula(paste("disp ~ obesity +", rhs)), design = des(EA[EA$sex == "Female", ])), "obesity")),
            cbind(group = "Male", ci(svyglm(as.formula(paste("disp ~ obesity +", rhs)), design = des(EA[EA$sex == "Male", ])), "obesity")))
G <- EA[EA$sex == "Female", ]; G$men <- ifelse(!is.na(G$RHQ010) & G$RHQ010 >= 7 & G$RHQ010 <= 20, 1, 0); G$ysm <- ifelse(G$men == 1, pmax(G$age - G$RHQ010, 0), 0)
G3 <- G[!is.na(G$RHQ010), ]
menarche <- rbind(cbind(model = "unadjusted", ci(svyglm(as.formula(paste("disp ~ obesity +", rhs)), design = des(G)), "obesity")),
  cbind(model = "menarche reached", ci(svyglm(as.formula(paste("disp ~ obesity + men +", rhs)), design = des(G)), "obesity")),
  cbind(model = "menarche and years since", ci(svyglm(as.formula(paste("disp ~ obesity + men + ysm +", rhs)), design = des(G)), "obesity")),
  cbind(model = "excluding missing age at menarche, unadjusted", ci(svyglm(as.formula(paste("disp ~ obesity +", rhs)), design = des(G3)), "obesity")),
  cbind(model = "excluding missing age at menarche, adjusted", ci(svyglm(as.formula(paste("disp ~ obesity + men + ysm +", rhs)), design = des(G3)), "obesity")))
ii <- match(EA$SEQN, ALT$SEQN); clus <- do.call(rbind, lapply(c("Female", "Male"), function(s) do.call(rbind, lapply(c("full", "cl_glyc", "cl_red", "cl_grow"), function(k) {
  e <- EA; e$yy <- ALT$alts[[k]][ii, "disp"]; cbind(sex = s, version = k, ci(svyglm(as.formula(paste("yy ~ obesity +", rhs)), design = des(e[e$sex == s, ])), "obesity")) }))))
save_der(D[, c("SEQN", "obesity")], "obesity_flag")
save_res(list(agreement = c(n = nrow(v), share = mean(v$ob_youth == (v$BMDBMIC == 4))), prevalence = with(D[!is.na(D$ob_youth), ], weighted.mean(ob_youth, WTMEC2YR)),
              stage = stage, p_interaction = pint, early_adolescence = ea, n_ea = c(n = nrow(EA), obese = sum(EA$obesity)), menarche = menarche,
              menarche_timing = with(G[G$men == 1, ], tapply(RHQ010, obesity, mean)), n_missing_menarche = sum(is.na(G$RHQ010)), clusters = clus), "obesity_youth")
msg("Agreement", round(mean(v$ob_youth == (v$BMDBMIC == 4)), 4), "| stage interaction p", round(pint, 2))
