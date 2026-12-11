# =============================================================================
# 21_axis_checks.R
# What defines the ageing axis (E3 targeted checks), using the primary mortality
# model with the core dysregulation as covariate so that only displacement changes.
#  a. folate and vitamin D: core 40 versus core plus folate and vitamin D (2011 to
#     2016); 54 analyte panel with and without folate and vitamin D (2013 to 2016)
#  b. leave one biomarker out (40 refits) and a secondary group check
#  c. dietary supplements and the folate and vitamin D component (2013 to 2016)
# Also exports alternative outcome versions (leave one out and cluster removals)
# used by the exposure screen follow up.
# Output: output/results/axis_checks.rds ; output/derived/alt_outcomes.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
AN <- load_der("analysis"); D <- AN$D; A <- load_der("mortality_data"); CV <- load_der("covariates")
FV <- c("LBDRFOSI","LBXSF3SI","LBXSF5SI","LBXSF2SI","LBXSF6SI","LBDFOTSI","LBXSF4SI","LBXVD2MS","LBXVD3MS","LBXVE3MS")
CL <- list(glyc = c("LBDSGLSI","LBXGH","LBDSBUSI"), red = c("LBXRDW","LBXMC","LBDSALSI","LBDSGBSI","LBDLYMNO"),
           alc = c("LBXSGTSI","LBXSATSI","LBXSASSI","LBXMCVSI","LBDHDDSI"), grow = c("LBXSAPSI","LBDSPHSI","LBDSCRSI"),
           redcell = c("LBXRDW","LBXMC","LBXMCVSI","LBXMCHSI","LBXHGB","LBXHCT","LBXRBCSI"))

des <- function(d) svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~wt, data = d)
coxj <- function(dd, extra = "") { m <- suppressMessages(svycoxph(as.formula(paste("Surv(t0,t1,ev) ~ dispx + dys + anycd + bmic + smk + edu", extra, "+ strata(sex, cycle)")), design = des(dd)))
  s <- summary(m)$conf.int; data.frame(est = s["dispx", 1], lo = s["dispx", 3], hi = s["dispx", 4]) }
X40 <- as.matrix(D[, CORE])

msg("Check a: folate and vitamin D")
R <- D[D$cycle %in% CYCLES[7:9], c("SEQN", "cycle", "sex", "age", "WTMEC2YR", CORE)]; for (v in FV) R[[v]] <- CV[[v]][match(R$SEQN, CV$SEQN)]
R <- R[complete.cases(R[, c(CORE, FV)]), ]
ma <- measures(R, as.matrix(R[, CORE])); mb <- measures(R, as.matrix(R[, c(CORE, FV)]))
AA <- A %>% inner_join(data.frame(SEQN = R$SEQN, da = ma$disp, db = mb$disp), by = "SEQN")
U <- D[D$cycle %in% CYCLES[8:9], c("SEQN", "cycle", "sex", "age", "WTMEC2YR", CORE)]
V54x <- c(FV, "LBXSCK", "LBXEST", "LBXSHBG", "LBXTST"); for (v in V54x) { x <- get_var(v, CYCLES[8:9]); U[[v]] <- x$value[match(U$SEQN, x$SEQN)] }
U <- U[complete.cases(U[, c(CORE, V54x)]), ]
m54 <- measures(U, as.matrix(U[, c(CORE, V54x)])); m44 <- measures(U, as.matrix(U[, c(CORE, setdiff(V54x, FV))]))
UU <- A %>% inner_join(data.frame(SEQN = U$SEQN, d54 = m54$disp, d44 = m44$disp), by = "SEQN")
check_a <- rbind(cbind(version = "Core 40, 2011 to 2016", coxj(AA %>% mutate(dispx = da))), cbind(version = "Core plus folate and vitamin D, 2011 to 2016", coxj(AA %>% mutate(dispx = db))),
                 cbind(version = "54 analyte panel, 2013 to 2016", coxj(UU %>% mutate(dispx = d54))), cbind(version = "54 minus folate and vitamin D, 2013 to 2016", coxj(UU %>% mutate(dispx = d44))))

msg("Check b: leave one biomarker out")
alts <- list(full = measures(D, X40))
for (v in CORE) alts[[paste0("loo_", v)]] <- measures(D, X40[, setdiff(CORE, v)])
for (k in names(CL)) alts[[paste0("cl_", k)]] <- measures(D, X40[, setdiff(CORE, CL[[k]])])
grp5 <- measures(D, X40[, setdiff(CORE, CL$red)]); grp8 <- measures(D, X40[, setdiff(CORE, c(CL$red, CL$glyc))])
fitalt <- function(v) coxj(A %>% inner_join(data.frame(SEQN = D$SEQN, dispx = v), by = "SEQN"))
loo <- do.call(rbind, lapply(c("full", paste0("loo_", CORE)), function(k) cbind(left_out = sub("loo_", "", k), fitalt(alts[[k]]$disp), cor_full = cor(alts[[k]]$disp, alts$full$disp))))
group <- rbind(cbind(check = "All 40", fitalt(alts$full$disp)), cbind(check = "Without RDW, globulin, lymphocytes, MCHC, albumin", fitalt(grp5$disp)),
               cbind(check = "Without these and glucose, HbA1c, urea", fitalt(grp8$disp)))
save_der(list(SEQN = D$SEQN, alts = lapply(alts, function(m) cbind(disp = m$disp, sexshift = m$sexshift, dys = m$dys))), "alt_outcomes")

msg("Check c: supplements")
Us <- U %>% left_join(CV %>% dplyr::select(SEQN, anysup, fasup, vdsup), by = "SEQN") %>% left_join(D %>% dplyr::select(SEQN, strat, psu), by = "SEQN")
Xs <- std_within(as.matrix(Us[, c(CORE, V54x)]), Us$cycle, Us$WTMEC2YR); Xs <- scale(Xs, m54$p$center, m54$p$scale)
L2 <- m54$load2; contrib <- sweep(Xs, 2, L2[colnames(Xs)], "*")
Us$fvcomp <- rowSums(contrib[, FV]); Us$restcomp <- rowSums(contrib[, setdiff(colnames(Xs), FV)]); Us$fvcomp <- Us$fvcomp / sd(Us$fvcomp); Us$restcomp <- Us$restcomp / sd(Us$restcomp)
Us <- Us[!is.na(Us$anysup), ]
ds <- svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~WTMEC2YR, data = Us)
eff <- function(y, x) { m <- svyglm(as.formula(paste(y, "~", x, "+ ns(age,4)*sex + cycle")), design = ds); ci <- confint(m)[x, ]; data.frame(outcome = y, exposure = x, est = coef(m)[x], lo = ci[1], hi = ci[2]) }
check_c <- do.call(rbind, lapply(c("anysup", "fasup", "vdsup"), function(x) rbind(eff("fvcomp", x), eff("restcomp", x))))
UA <- A %>% inner_join(Us %>% dplyr::select(SEQN, fvcomp, restcomp, anysup), by = "SEQN")
msplit <- suppressMessages(svycoxph(Surv(t0, t1, ev) ~ fvcomp + restcomp + dys + anycd + bmic + smk + edu + strata(sex, cycle), design = des(UA)))
split_hr <- summary(msplit)$conf.int[c("fvcomp", "restcomp"), c(1, 3, 4)]
save_res(list(check_a = check_a, n_a = c(all = nrow(R), adults = nrow(AA), deaths = sum(AA$ev)), loadings_a = mb$load2, loadings_44 = m44$load2,
              loo = loo, group = group, check_c = check_c, split_hr = split_hr, n_c = nrow(Us), sup_share = with(Us, c(any = weighted.mean(anysup, WTMEC2YR)))), "axis_checks")
msg("Check a:", paste(sprintf("%.2f", check_a$est), collapse = ", "), "| group:", paste(sprintf("%.2f", group$est), collapse = ", "))
