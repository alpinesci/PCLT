# =============================================================================
# 23_clocks_dnam.R
# E5: DNA methylation clocks (NHANES 1999 to 2002, adults 50 to 79 with the core
# panel and mortality linkage), weights WTDN4YR.
#  - accelerations: standardised residuals of each clock on age (primary) and on
#    age plus six estimated cell fractions (cell composition sensitivity)
#  - E5a placement: correlations with displacement and dysregulation, bootstrap
#    interval of the difference (1,000, seed 5), variance explained
#  - E5b mortality: clocks alone and jointly with dysregulation and displacement;
#    Harrell's C with a design based bootstrap of differences (300, seed 9)
#  - E5c smoking: current smoking and log cotinine against every measure; the
#    dysregulation association adjusted for GrimAge2 and its pack years surrogate
#  - follow up checks: first generation clock mortality per 5 years; extrinsic
#    versus intrinsic; reverse causation (2 and 5 years); no chronic disease;
#    eGFR (CKD-EPI 2021); GrimAge2 plus blood PhenoAge; cluster removal; the ten
#    GrimAge2 surrogates; dysregulation by chronic disease interaction; winsorised
#  - clock map in the common sample (with blood PhenoAge and KDM)
# Output: output/results/clocks_dnam.rds (summaries) ; output/derived/clocks_dnam_participants.rds (participant level)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
f <- list.files(DIR$dnam, pattern = "dnmepi", ignore.case = TRUE, full.names = TRUE)[1]
M <- as.data.frame(zap_labels(if (grepl("xpt$", f, ignore.case = TRUE)) read_xpt(f) else read_sas(f))) %>% filter(!is.na(HorvathAge))
A <- load_der("mortality_data"); CV <- load_der("covariates"); ALT <- load_der("alt_outcomes"); D <- load_der("analysis")$D; CB <- load_res("clocks_blood"); CBP <- load_der("clocks_blood_participants")
P <- A %>% inner_join(M, by = "SEQN") %>% left_join(CV %>% dplyr::select(SEQN, SMQ020, SMQ040, LBXCOT), by = "SEQN") %>% filter(WTDN4YR > 0, !is.na(GrimAge2Mort))
P$smoke <- ifelse(P$SMQ020 %in% 2, 0, ifelse(P$SMQ020 %in% 1 & P$SMQ040 %in% 1:2, 1, ifelse(P$SMQ020 %in% 1 & P$SMQ040 %in% 3, 0, NA)))
P$lcot <- log(pmax(P$LBXCOT, 0.011))
invariant(nrow(P) == 2174 && sum(P$ev) == 1018, "methylation sample 2,174 with 1,018 deaths")
CLK <- c(Horvath = "HorvathAge", Hannum = "HannumAge", SkinBlood = "SkinBloodAge", PhenoAge = "PhenoAge", GrimAge = "GrimAgeMort",
         GrimAge2 = "GrimAge2Mort", DunedinPoAm = "DunedinPoAm", DNAmTL = "HorvathTelo")
CELLS <- "CD8TPP + CD4TPP + Nkcell + Bcell + MonoPP + NeuPP"
for (k in names(CLK)) { P[[paste0(k, "_a")]] <- as.vector(scale(resid(lm(P[[CLK[k]]] ~ P$age, na.action = na.exclude))))
  P[[paste0(k, "_c")]] <- as.vector(scale(resid(lm(as.formula(paste(CLK[k], "~ age +", CELLS)), P, na.action = na.exclude)))) }
des <- function(d) svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~WTDN4YR, data = droplevels(d))
hr <- function(m, v) { s <- summary(m)$conf.int; data.frame(term = v, est = s[v, 1], lo = s[v, 3], hi = s[v, 4]) }
cx <- function(f, d = P, covs = "+ anycd + bmic + smk + edu") suppressMessages(svycoxph(as.formula(paste("Surv(t0,t1,ev) ~", f, covs, "+ strata(sex, cycle)")), design = des(d)))

msg("E5a placement")
set.seed(5)
place <- do.call(rbind, lapply(c("_a", "_c"), function(suf) do.call(rbind, lapply(names(CLK), function(k) { x <- P[[paste0(k, suf)]]
  bt <- replicate(1000, { i <- sample.int(nrow(P), replace = TRUE); cor(x[i], P$disp[i]) - cor(x[i], P$dys[i]) })
  r2 <- function(f) summary(lm(as.formula(f), data.frame(x = x, disp = P$disp, dys = P$dys), weights = P$WTDN4YR))$r.squared
  data.frame(version = ifelse(suf == "_a", "primary", "cell adjusted"), clock = k, r_disp = cor(x, P$disp), r_dys = cor(x, P$dys),
             diff_lo = quantile(bt, .025), diff_hi = quantile(bt, .975), R2_both = r2("x ~ disp + dys")) }))))
msg("E5b mortality")
mort <- rbind(cbind(model = "dys alone", hr(cx("dys"), "dys")), cbind(model = "disp alone", hr(cx("disp"), "disp")),
  do.call(rbind, lapply(c("GrimAge2", "GrimAge", "PhenoAge", "DunedinPoAm", "Horvath", "Hannum", "SkinBlood"), function(k) { v <- paste0(k, "_a")
    rbind(cbind(model = paste(k, "alone"), hr(cx(v), v)), cbind(model = paste(k, "+ dys"), hr(cx(paste(v, "+ dys")), c(v, "dys"))),
          cbind(model = paste(k, "+ dys + disp"), hr(cx(paste(v, "+ dys + disp")), c(v, "dys", "disp")))) })),
  cbind(model = "GrimAge2 cell adjusted + dys + disp", hr(cx("GrimAge2_c + dys + disp"), c("GrimAge2_c", "dys", "disp"))))
cs <- function(d) sapply(c("", "+GrimAge2_a", "+dys", "+GrimAge2_a+dys", "+GrimAge2_a+dys+disp"), function(f) coxph(as.formula(paste("Surv(t0,t1,ev) ~ anycd + bmic + smk + edu", f, "+ strata(sex,cycle)")), data = d)$concordance["concordance"])
cl <- split(seq_len(nrow(P)), P$psu); st <- tapply(names(cl), sub(" [^ ]+$", "", names(cl)), identity); set.seed(9)
cB <- t(sapply(1:300, function(b) { ids <- unlist(lapply(st, function(u) sample(u, length(u), TRUE)), use.names = FALSE); cs(P[unlist(cl[ids], use.names = FALSE), ]) }))
per5 <- do.call(rbind, lapply(c("Horvath", "Hannum", "SkinBlood", "PhenoAge", "GrimAge", "GrimAge2"), function(k) { v <- paste0(k, "_a"); sdy <- sd(resid(lm(P[[CLK[k]]] ~ P$age)))
  s <- summary(cx(v))$conf.int[v, ]; data.frame(clock = k, sd_years = sdy, est = s[1]^(5 / sdy), lo = s[3]^(5 / sdy), hi = s[4]^(5 / sdy)) }))
msg("E5c smoking")
P$race <- factor(P$RIDRETH1); P$lcot_sd <- as.vector(scale(P$lcot)); P$pk <- as.vector(scale(P$PACKYRSMort))
lin <- function(y, x, extra = "") { m <- svyglm(as.formula(paste(y, "~", x, "+ ns(age,3)*sex + race + edu + cycle", extra)), design = des(P)); s <- summary(m)$coefficients
  data.frame(outcome = y, exposure = x, adjust = extra, est = s[x, 1], lo = s[x, 1] - 1.96 * s[x, 2], hi = s[x, 1] + 1.96 * s[x, 2]) }
smoking <- rbind(do.call(rbind, lapply(c(paste0(names(CLK), "_a"), "disp", "dys"), function(y) rbind(lin(y, "smoke"), lin(y, "lcot_sd")))),
                 lin("dys", "smoke", "+ GrimAge2_a"), lin("dys", "smoke", "+ pk"), lin("GrimAge2_a", "smoke", "+ dys"))
msg("Follow up checks")
fu <- list()
fu$reference <- hr(cx("GrimAge2_a + dys"), "dys")
for (y in c(2, 5)) { d <- P[(P$t1 - P$t0) >= y, ]; d$t0 <- d$t0 + y; fu[[paste0("exclude_first_", y)]] <- cbind(n = nrow(d), deaths = sum(d$ev), hr(cx("GrimAge2_a + dys", d), "dys")) }
d <- P[P$anycd == 0, ]; fu$no_chronic <- rbind(hr(cx("dys", d, "+ bmic + smk + edu"), "dys"), hr(cx("GrimAge2_a", d, "+ bmic + smk + edu"), "GrimAge2_a"), hr(cx("GrimAge2_a + dys", d, "+ bmic + smk + edu"), c("GrimAge2_a", "dys")))
scr <- D$LBDSCRSI[match(P$SEQN, D$SEQN)] / 88.42; fem <- P$sex == "Female"; kk <- ifelse(fem, .7, .9); al <- ifelse(fem, -.241, -.302)
P$egfr10 <- 142 * pmin(scr / kk, 1)^al * pmax(scr / kk, 1)^-1.2 * 0.9938^P$age * ifelse(fem, 1.012, 1) / 10
fu$egfr <- hr(cx("GrimAge2_a + dys + egfr10"), c("dys", "egfr10"))
Q <- P %>% inner_join(CBP$pheno_data, by = "SEQN"); fu$grimage2_phenoage <- cbind(n = nrow(Q), deaths = sum(Q$ev), hr(cx("GrimAge2_a + paa + dys", Q), c("dys", "GrimAge2_a", "paa")))
ii <- match(P$SEQN, ALT$SEQN); for (k in c("glyc", "red", "alc", "grow")) P[[paste0("dys_", k)]] <- ALT$alts[[paste0("cl_", k)]][ii, "dys"]
fu$cluster_removal <- do.call(rbind, lapply(c("glyc", "red", "alc", "grow"), function(k) cbind(cluster = k, hr(cx(paste0("GrimAge2_a + dys_", k)), paste0("dys_", k)))))
SUR <- c("PACKYRSMort", "ADMMort", "B2MMort", "CystatinCMort", "GDF15Mort", "LeptinMort", "CRPMort", "logA1CMort", "PAI1Mort", "TIMP1Mort"); for (s in SUR) P[[paste0("z_", s)]] <- as.vector(scale(P[[s]]))
fu$surrogates <- rbind(hr(cx(paste("GrimAge2_a + dys +", paste0("z_", SUR, collapse = " + "))), "dys"), hr(cx(paste("dys +", paste0("z_", SUR, collapse = " + "))), "dys"))
mi <- cx("GrimAge2_a + dys*anycd"); b <- coef(mi); V <- vcov(mi)
fu$interaction <- list(p = summary(mi)$coefficients["dys:anycd", "Pr(>|z|)"], by_group = do.call(rbind, lapply(0:1, function(g) { cv <- setNames(rep(0, length(b)), names(b)); cv["dys"] <- 1; if (g == 1) cv["dys:anycd"] <- 1
  e <- sum(cv * b); se <- sqrt(drop(t(cv) %*% V %*% cv)); data.frame(chronic = g, n = sum(P$anycd == g), deaths = sum(P$ev[P$anycd == g]), sd_dys = sd(P$dys[P$anycd == g]), est = exp(e), lo = exp(e - 1.96 * se), hi = exp(e + 1.96 * se)) })))
qy <- quantile(D$dys, .99); P$dysw <- pmin(P$dys, qy) / sd(pmin(D$dys, qy)); fu$winsorised <- hr(cx("GrimAge2_a + dysw"), "dysw")
set.seed(3)
fu$extrinsic_intrinsic <- do.call(rbind, lapply(c("Horvath", "Hannum", "SkinBlood"), function(k) do.call(rbind, lapply(c("disp", "dys"), function(y) { a <- P[[paste0(k, "_a")]]; c2 <- P[[paste0(k, "_c")]]
  bt <- replicate(1000, { i <- sample.int(nrow(P), replace = TRUE); cor(a[i], P[[y]][i]) - cor(c2[i], P[[y]][i]) })
  data.frame(clock = k, outcome = y, extrinsic = cor(a, P[[y]]), intrinsic = cor(c2, P[[y]]), lo = quantile(bt, .025), hi = quantile(bt, .975)) }))))
msg("Clock map")
PM <- P %>% left_join(CBP$kdm_data, by = "SEQN") %>% left_join(CBP$pheno_data, by = "SEQN"); set.seed(2)
map <- do.call(rbind, lapply(c(Horvath = "Horvath_a", Hannum = "Hannum_a", SkinBlood = "SkinBlood_a", DNAmPhenoAge = "PhenoAge_a", GrimAge = "GrimAge_a", GrimAge2 = "GrimAge2_a",
  DunedinPoAm = "DunedinPoAm_a", BloodPhenoAge = "paa", KDM = "kaa"), function(v) { x <- PM[[v]]; ok <- !is.na(x)
  bb <- replicate(1000, { i <- sample(which(ok), replace = TRUE); c(cor(x[i], PM$disp[i]), cor(x[i], PM$dys[i])) })
  s <- summary(cx(v, PM[ok, ]))$conf.int[1, ]
  data.frame(var = v, r_disp = cor(x[ok], PM$disp[ok]), lo_d = quantile(bb[1, ], .025), hi_d = quantile(bb[1, ], .975), r_dys = cor(x[ok], PM$dys[ok]),
             lo_y = quantile(bb[2, ], .025), hi_y = quantile(bb[2, ], .975), hr = s[1], hr_lo = s[3], hr_hi = s[4]) }))
map$clock <- rownames(map)
save_der(P[, c("SEQN", "sex", "age", "WTDN4YR", "psu", "strat", "GrimAge2_a", "disp", "dys")], "clocks_dnam_participants")   # participant level: derived only
save_res(list(n = nrow(P), deaths = sum(P$ev), place = place, mortality = mort, c_point = cs(P), c_boot = cB, per5 = per5, smoking = smoking, followup = fu, map = map), "clocks_dnam")
msg("E5 sample", nrow(P), "deaths", sum(P$ev), "| dys beyond GrimAge2", round(fu$reference$est, 2))
