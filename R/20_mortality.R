# =============================================================================
# 20_mortality.R
# E3: displacement, dysregulation and mortality (2019 public use Linked Mortality
# Files). Adults 18 to 79, linkage eligible, complete core panel. Survey weighted
# Cox models with age as the time scale, stratified by sex and cycle, adjusted for
# any chronic disease, BMI category, smoking and education; examination weights
# adjusted for linkage eligibility within cells of cycle, sex, age group and race
# and ethnicity, divided by 10.
# Also: sensitivity analyses (cycle as covariate, unadjusted weights, 3 year
# window, 2013 to 2016 only), follow up bands, proportional hazards test,
# subgroups, fifths, cause specific hazards (Holm), Harrell's C, top 1% winsorised.
# Output: output/derived/mortality_data.rds ; output/results/mortality.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
D <- load_der("analysis")$D; CV <- load_der("covariates")
A <- D %>% dplyr::select(SEQN, cycle, sex, age, WTMEC2YR, SDMVPSU, SDMVSTRA, RIDRETH1, DMDEDUC2, disp, dys, sexshift) %>%
  inner_join(CV %>% dplyr::select(SEQN, ncond, smk, BMXBMI, ELIGSTAT, MORTSTAT, UCOD, PERMTH_EXM), by = "SEQN") %>% filter(age >= 18, age <= 79)
A$agegrp <- cut(A$age, c(17, 39, 59, 79))
A <- A %>% group_by(cycle, sex, agegrp, RIDRETH1) %>% mutate(wadj = WTMEC2YR * sum(WTMEC2YR) / sum(WTMEC2YR[ELIGSTAT %in% 1])) %>% ungroup() %>%
  filter(ELIGSTAT %in% 1, !is.na(PERMTH_EXM)) %>%
  mutate(edu = factor(case_when(DMDEDUC2 %in% 1:2 ~ "lt_hs", DMDEDUC2 == 3 ~ "hs", DMDEDUC2 %in% 4:5 ~ "gt_hs", TRUE ~ "missing")),
         bmic = factor(cut(BMXBMI, c(0, 18.5, 25, 30, 100), right = FALSE), exclude = NULL), smk = factor(smk), anycd = as.integer(ncond > 0),
         t0 = age, t1 = pmax(age + PERMTH_EXM / 12, age + 0.5 / 12), ev = MORTSTAT, strat = paste(cycle, SDMVSTRA), psu = paste(cycle, SDMVSTRA, SDMVPSU),
         wt = wadj / 10, wtu = WTMEC2YR / 10, cyc = factor(cycle)) %>% as.data.frame()
invariant(nrow(A) == 48532 && sum(A$ev) == 5254, "mortality sample 48,532 with 5,254 deaths")
save_der(A, "mortality_data")
des <- function(d, w = "wt") svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = as.formula(paste0("~", w)), data = d)
COV <- "+ anycd + bmic + smk + edu"
hr <- function(m, v) { s <- summary(m)$conf.int; data.frame(term = v, est = s[v, 1], lo = s[v, 3], hi = s[v, 4]) }
cox <- function(rhs, d = A, w = "wt", st = "+ strata(sex, cycle)", y = "Surv(t0,t1,ev)") suppressMessages(svycoxph(as.formula(paste(y, "~", rhs, COV, st)), design = des(d, w)))
trio <- function(lab, ...) rbind(cbind(analysis = lab, model = "alone", hr(cox("disp", ...), "disp")), cbind(analysis = lab, model = "alone", hr(cox("dys", ...), "dys")),
                                 cbind(analysis = lab, model = "joint", hr(cox("disp + dys", ...), c("disp", "dys"))))
msg("Primary and sensitivity models")
A3 <- A %>% mutate(ev3 = ifelse(t1 - t0 > 3, 0, ev), t13 = pmin(t1, t0 + 3))
main <- rbind(trio("Primary"), trio("Cycle as covariate", st = "+ cyc + strata(sex)"), trio("Unadjusted weights", w = "wtu"),
              trio("First 3 years", d = A3, y = "Surv(t0,t13,ev3)"), trio("Cycles 2013 to 2016", d = A[A$cycle %in% CYCLES[8:9], ]))
msg("Follow up bands, subgroups, fifths")
S <- survSplit(Surv(fu0, fu1, ev) ~ ., data = A %>% mutate(fu0 = 0, fu1 = t1 - t0), cut = c(5, 10), start = "s0", end = "s1", episode = "band", event = "ev") %>%
  mutate(a0 = t0 + s0, a1 = t0 + s1, band = factor(band, labels = c("0 to 5", "5 to 10", "over 10")))
mb <- suppressMessages(svycoxph(Surv(a0, a1, ev) ~ disp:band + dys:band + anycd + bmic + smk + edu + strata(sex, cycle), design = des(S)))
bands <- hr(mb, grep(":", names(coef(mb)), value = TRUE))
ph <- cox.zph(coxph(Surv(t0, t1, ev) ~ disp + dys + anycd + bmic + smk + edu + strata(sex, cycle), data = A, weights = wt))$table[c("disp", "dys"), "p"]
sub <- rbind(cbind(group = "18 to 64", hr(cox("disp + dys", A[A$age < 65, ]), c("disp", "dys"))), cbind(group = "65 to 79", hr(cox("disp + dys", A[A$age >= 65, ]), c("disp", "dys"))),
             cbind(group = "Females", hr(cox("disp + dys", A[A$sex == "Female", ], st = "+ strata(cycle)"), c("disp", "dys"))),
             cbind(group = "Males", hr(cox("disp + dys", A[A$sex == "Male", ], st = "+ strata(cycle)"), c("disp", "dys"))))
A$dysq <- cut(A$dys, quantile(A$dys, 0:5 / 5), include.lowest = TRUE, labels = paste0("Q", 1:5)); A$dispq <- cut(A$disp, quantile(A$disp, 0:5 / 5), include.lowest = TRUE, labels = paste0("Q", 1:5))
fifths <- rbind(cbind(comp = "Dysregulation", hr(cox("dysq + disp"), paste0("dysq", c("Q2", "Q3", "Q4", "Q5")))), cbind(comp = "Displacement", hr(cox("dispq + dys"), paste0("dispq", c("Q2", "Q3", "Q4", "Q5")))))
cindex <- sapply(c(covariates = "", displacement = "+ disp", dysregulation = "+ dys", both = "+ disp + dys"), function(r)
  coxph(as.formula(paste("Surv(t0,t1,ev) ~ anycd + bmic + smk + edu", r, "+ strata(sex, cycle)")), data = A)$concordance["concordance"])
msg("Cause specific")
A$cause <- with(A, case_when(ev == 0 ~ NA_character_, UCOD == 1 ~ "Heart disease", UCOD == 2 ~ "Cancer", UCOD == 3 ~ "Chronic lower respiratory",
  UCOD == 5 ~ "Cerebrovascular", UCOD == 6 ~ "Alzheimer's", UCOD == 7 ~ "Diabetes", UCOD == 9 ~ "Kidney", TRUE ~ "All other"))
early <- A$cycle %in% CYCLES[1:8]   # nine cause groups are available for 1999 to 2014 only
cause <- do.call(rbind, lapply(c("Heart disease", "Cancer", "Chronic lower respiratory", "Cerebrovascular", "Alzheimer's", "Diabetes", "Kidney", "All other"), function(cz) {
  d <- if (cz %in% c("Heart disease", "Cancer")) A else A[early, ]; d$evc <- as.integer(!is.na(d$cause) & d$cause == cz)
  m <- suppressMessages(svycoxph(Surv(t0, t1, evc) ~ disp + dys + anycd + bmic + smk + edu + strata(sex, cycle), design = des(d)))
  pv <- summary(m)$coefficients[c("disp", "dys"), "Pr(>|z|)"]
  cbind(cause = cz, deaths = sum(d$evc), hr(m, c("disp", "dys")), p = pv) }))
cause$holm <- NA; for (k in c("disp", "dys")) cause$holm[cause$term == k] <- p.adjust(cause$p[cause$term == k], "holm")
msg("Winsorised sensitivity")
qd <- quantile(D$disp, .99); qy <- quantile(D$dys, .99)
A$dispw <- pmin(A$disp, qd) / sd(pmin(D$disp, qd)); A$dysw <- pmin(A$dys, qy) / sd(pmin(D$dys, qy))
wins <- rbind(cbind(model = "alone", hr(cox("dispw"), "dispw")), cbind(model = "alone", hr(cox("dysw"), "dysw")), cbind(model = "joint", hr(cox("dispw + dysw"), c("dispw", "dysw"))))
save_res(list(n = nrow(A), deaths = sum(A$ev), main = main, bands = bands, ph = ph, subgroups = sub, fifths = fifths, cindex = cindex,
              cause = cause, winsorised = wins, wins_thresholds = c(disp = unname(qd), dys = unname(qy))), "mortality")
msg(sprintf("n %d, deaths %d | joint: displacement %.2f, dysregulation %.2f", nrow(A), sum(A$ev),
            main$est[main$analysis == "Primary" & main$model == "joint" & main$term == "disp"], main$est[main$analysis == "Primary" & main$model == "joint" & main$term == "dys"]))
