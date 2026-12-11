# =============================================================================
# 40_menopause.R
# E2 menopause on the pooled NHANES core panel (KNHANES parts in 52_knhanes_meno.R).
# Sex axis position = individual PC1 score on the pooled reference (higher = closer to
# males); expressed also as % of the young adult sex gap (male minus female mean
# PC1 of the cell means at 30 to 40, identical to the KNHANES definition).
#  - prevalence by age (natural menopause or hysterectomy among females with status)
#  - E2a drift 40 to 50: menstruating females 35 to 55 versus males (negative control),
#    natural spline with knots 42 and 48; curves 35 to 55 relative to 40; onset by
#    segmented regression on cell means (200 bootstraps, seed 1)
#  - E2b hormone therapy, postmenopausal females 40 to 65: direct questions
#    (1999 to 2012) and systemic estrogen prescriptions (all cycles); current and past
#    versus never
#  - E2c females 40 to 60 by status: dysregulation, PC1, displacement, sex axis shift
#  - E2d years since natural menopause: Wald, Rao Scott and AIC
#  - red cell check (displacement without seven red cell indices; RDW, MCHC, haemoglobin)
#  - status by age (2 year bins) for the figure
#  - exploratory (addition B): GrimAge2 acceleration and menopause in the methylation sample
# Output: output/results/menopause.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
D <- load_der("screen_data"); AN <- load_der("analysis")$D; CV <- load_der("covariates"); ALT <- load_der("alt_outcomes"); E1 <- load_res("e1")
D <- D %>% left_join(AN %>% dplyr::select(SEQN, pc1, LBXRDW, LBXMC, LBXHGB), by = "SEQN") %>%
  left_join(CV %>% dplyr::select(SEQN, meno, RHQ060, RHQ540, ht_direct, est_sys), by = "SEQN")
# young adult sex gap: male minus female mean PC1 of the cell means at ages 30 to 40, as in KNHANES (52_knhanes_meno.R) and the Methods
C <- E1$C; gap <- abs(mean(C$PC1[C$sex == "Male" & C$age %in% 30:40]) - mean(C$PC1[C$sex == "Female" & C$age %in% 30:40]))
des <- function(d) { d$ww <- d$WTMEC2YR / length(unique(d$cycle)); svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = d) }
CVS <- "race + cyc + edu_c + inc_c"
co <- function(m, k) { s <- summary(m)$coefficients; data.frame(term = k, est = s[k, 1], lo = s[k, 1] - 1.96 * s[k, 2], hi = s[k, 1] + 1.96 * s[k, 2]) }

W <- D %>% filter(sex == "Female", meno %in% c("menstruating", "natural", "hysterectomy"))
prev <- W %>% group_by(age) %>% summarise(prev = 100 * weighted.mean(meno != "menstruating", WTMEC2YR), n = n())

# E2a
KN <- c(42, 48); BD <- c(35, 55)
drift <- function(d) { B <- ns(d$age, knots = KN, Boundary.knots = BD); colnames(B) <- paste0("S", 1:3); d <- cbind(d, B)
  m <- svyglm(as.formula(paste("pc1 ~ S1+S2+S3 +", CVS)), design = des(d)); b <- coef(m)[paste0("S", 1:3)]; V <- vcov(m)[paste0("S", 1:3), paste0("S", 1:3)]
  ch <- function(a0, a1) { dv <- as.vector(ns(a1, knots = KN, Boundary.knots = BD) - ns(a0, knots = KN, Boundary.knots = BD)); c(sum(dv * b), sqrt(drop(t(dv) %*% V %*% dv))) }
  list(n = nrow(d), change_40_50 = ch(40, 50), curve = t(sapply(35:55, function(a) ch(40, a)))) }
Fm <- D[D$sex == "Female" & D$age >= 35 & D$age <= 55 & D$meno %in% "menstruating", ]; Mm <- D[D$sex == "Male" & D$age >= 35 & D$age <= 55, ]
dF <- drift(Fm); dM <- drift(Mm)
cm <- function(x) { a <- tapply(x$pc1 * x$WTMEC2YR, x$age, sum) / tapply(x$WTMEC2YR, x$age, sum); data.frame(age = as.numeric(names(a)), y = as.vector(a)) }
onset <- function(x) seg_psi(seg_best(lm(y ~ age, cm(x)), 1, 45), 1)
set.seed(1); ob <- replicate(200, onset(Fm[unlist(lapply(split(seq_len(nrow(Fm)), Fm$age), function(i) i[sample.int(length(i), replace = TRUE)])), ]))
e2a <- list(females = dF[1:2], males = dM[1:2], difference = c(dF$change_40_50[1] - dM$change_40_50[1], sqrt(dF$change_40_50[2]^2 + dM$change_40_50[2]^2)),
            onset = c(est = onset(Fm), lo = unname(quantile(ob, .025, na.rm = TRUE)), hi = unname(quantile(ob, .975, na.rm = TRUE))),
            curves = rbind(data.frame(group = "Menstruating females", age = 35:55, est = dF$curve[, 1], se = dF$curve[, 2]), data.frame(group = "Males", age = 35:55, est = dM$curve[, 1], se = dM$curve[, 2])))

# E2b
P <- D %>% filter(sex == "Female", age >= 40, age <= 65, meno %in% c("natural", "hysterectomy")) %>% mutate(type = factor(meno))
ht <- function(d, curvar, extra = "+ type") { d$grp <- ifelse(d[[curvar]] %in% 1, "current", ifelse(d$RHQ540 %in% 2, "never", ifelse(d$RHQ540 %in% 1, "past", NA))); d <- d[!is.na(d$grp), ]; d$grp <- relevel(factor(d$grp), "never")
  m <- svyglm(as.formula(paste("pc1 ~ grp + ns(age,3)", extra, "+", CVS)), design = des(d)); cbind(n_current = sum(d$grp == "current"), n_never = sum(d$grp == "never"), co(m, c("grpcurrent", "grppast"))) }
N <- P[P$meno == "natural" & !is.na(P$RHQ060) & P$RHQ060 <= P$age & P$RHQ060 >= 30, ]; N$ysm <- N$age - N$RHQ060
e2b <- rbind(cbind(source = "direct questions, 1999 to 2012", ht(P[P$cycle <= "2011-2012", ], "ht_direct")), cbind(source = "prescriptions, 1999 to 2018", ht(P, "est_sys")),
             cbind(source = "prescriptions, natural menopause, adjusted for years since menopause", ht(N, "est_sys", "+ ysm")))

# E2c and red cell check
Cc <- D %>% filter(sex == "Female", age >= 40, age <= 60, meno %in% c("menstruating", "natural", "hysterectomy")) %>% mutate(st = relevel(factor(meno), "menstruating"))
Cc$disp_nored <- ALT$alts$cl_redcell[match(Cc$SEQN, ALT$SEQN), "disp"]
e2c <- do.call(rbind, lapply(c("dys", "pc1", "disp", "sexshift", "disp_nored", "LBXRDW", "LBXMC", "LBXHGB"), function(y) cbind(outcome = y, co(svyglm(as.formula(paste(y, "~ st + ns(age,3) +", CVS)), design = des(Cc)), c("stnatural", "sthysterectomy")))))
# E2d
Y <- D %>% filter(sex == "Female", age >= 40, meno %in% "natural", !is.na(RHQ060), RHQ060 >= 30, RHQ060 <= age) %>% mutate(ysm5 = (age - RHQ060) / 5)
dsy <- des(Y); m1 <- svyglm(as.formula(paste("pc1 ~ ns(age,3) +", CVS)), design = dsy); m2 <- svyglm(as.formula(paste("pc1 ~ ns(age,3) + ysm5 +", CVS)), design = dsy)
e2d <- list(n = nrow(Y), est = co(m2, "ysm5"), wald_p = regTermTest(m2, ~ysm5)$p, rao_scott_p = regTermTest(m2, ~ysm5, method = "LRT")$p, aic_diff = unname(AIC(m2)["AIC"] - AIC(m1)["AIC"]))
# status by age (2 year bins, % of the sex gap) for the figure
bins <- Cc %>% mutate(ab = cut(age, seq(39, 61, 2)), status = c(menstruating = "Menstruating", natural = "Natural menopause", hysterectomy = "Hysterectomy")[meno]) %>%
  group_by(status, ab) %>% filter(n() >= 15) %>% summarise(a = weighted.mean(age, WTMEC2YR), mu = 100 * weighted.mean(pc1, WTMEC2YR) / gap,
  se = 100 * sqrt(sum((WTMEC2YR / sum(WTMEC2YR))^2 * (pc1 - weighted.mean(pc1, WTMEC2YR))^2)) / gap)
# exploratory: methylation sample
MD <- load_der("clocks_dnam_participants") %>% filter(sex == "Female") %>% left_join(D %>% dplyr::select(SEQN, meno, RHQ060, pc1, race), by = "SEQN") %>%
  left_join(load_der("mortality_data") %>% dplyr::select(SEQN, edu, smkc = smk), by = "SEQN")
dm <- function(d) svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~WTDN4YR, data = d)
NN <- MD[MD$meno %in% "natural" & !is.na(MD$RHQ060) & MD$RHQ060 >= 30 & MD$RHQ060 <= MD$age, ]; NN$am5 <- NN$RHQ060 / 5
HH <- MD[MD$meno %in% c("natural", "hysterectomy"), ]; HH$hyst <- as.numeric(HH$meno == "hysterectomy"); HH$pc1r <- resid(lm(pc1 ~ ns(age, 2), HH)); HH$pc1r <- HH$pc1r / sd(HH$pc1r)
expl <- rbind(cbind(analysis = "age at natural menopause, per 5 years", n = nrow(NN), co(svyglm(GrimAge2_a ~ am5 + ns(age, 2) + race + edu + smkc, design = dm(NN)), "am5")),
              cbind(analysis = "hysterectomy vs natural menopause", n = nrow(HH), co(svyglm(GrimAge2_a ~ hyst + ns(age, 2) + race + edu + smkc, design = dm(HH)), "hyst")),
              cbind(analysis = "sex axis position, per SD", n = nrow(HH), co(svyglm(GrimAge2_a ~ pc1r + ns(age, 2) + race + edu + smkc, design = dm(HH)), "pc1r")))
save_res(list(gap = gap, prevalence = prev, e2a = e2a, e2b = e2b, e2c = e2c, n_e2c = table(Cc$st), e2d = e2d, status_bins = bins, exploratory = expl), "menopause")
msg(sprintf("E2a females %.2f, males %.2f | E2c natural, dysregulation %.3f", dF$change_40_50[1], dM$change_40_50[1], e2c$est[e2c$outcome == "dys" & e2c$term == "stnatural"]))
