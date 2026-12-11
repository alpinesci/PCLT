# =============================================================================
# 25_mortality_crossclass.R
# Secondary analysis: thirds of displacement crossed with thirds of
# dysregulation and mortality (E3 model). Key contrasts A (on time but dysregulated),
# B (displaced but regulated), C (high on both), C versus A and B; 10 year mortality
# from age 60 to 70 at weighted mean covariates, by sex; interaction tests.
# Output: output/results/mortality_crossclass.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
A <- load_der("mortality_data")
des <- function(d) svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~wt, data = d)
COV <- "+ anycd + bmic + smk + edu"
cox <- function(rhs, st = "+ strata(sex, cycle)") suppressMessages(svycoxph(as.formula(paste("Surv(t0,t1,ev) ~", rhs, COV, st)), design = des(A)))
wq <- function(x, w, p) { o <- order(x); cw <- cumsum(w[o]) / sum(w); sapply(p, function(q) x[o][which(cw >= q)[1]]) }
cd <- wq(A$disp, A$wt, c(1, 2) / 3); cy <- wq(A$dys, A$wt, c(1, 2) / 3)
A$td <- cut(A$disp, c(-Inf, cd, Inf), labels = c("D1", "D2", "D3")); A$ty <- cut(A$dys, c(-Inf, cy, Inf), labels = c("Y1", "Y2", "Y3"))
A$g9 <- relevel(factor(paste(A$td, A$ty)), "D1 Y1")
A$g5 <- factor(ifelse(A$g9 == "D1 Y1", "Reference", ifelse(A$td %in% c("D1", "D2") & A$ty == "Y3", "A", ifelse(A$td == "D3" & A$ty %in% c("Y1", "Y2"), "B", ifelse(A$td == "D3" & A$ty == "Y3", "C", "Other")))),
               levels = c("Reference", "A", "B", "C", "Other"))
msg("Nine group model")
m9 <- cox("g9"); s9 <- summary(m9)$conf.int; g9 <- data.frame(group = sub("^g9", "", rownames(s9)[grepl("^g9", rownames(s9))]), est = s9[grepl("^g9", rownames(s9)), 1], lo = s9[grepl("^g9", rownames(s9)), 3], hi = s9[grepl("^g9", rownames(s9)), 4])
g9 <- rbind(data.frame(group = "D1 Y1", est = 1, lo = 1, hi = 1), g9); g9$n <- as.vector(table(A$g9)[g9$group]); g9$deaths <- as.vector(tapply(A$ev, A$g9, sum)[g9$group])
msg("Contrast model")
m5 <- cox("g5"); b <- coef(m5); V <- vcov(m5); kk <- paste0("g5", c("A", "B", "C"))
ctr <- function(a, z) { cv <- setNames(rep(0, length(b)), names(b)); cv[a] <- 1; if (!is.null(z)) cv[z] <- -1; e <- sum(cv * b); se <- sqrt(drop(t(cv) %*% V %*% cv)); c(est = exp(e), lo = exp(e - 1.96 * se), hi = exp(e + 1.96 * se)) }
contrasts <- rbind(`A: on time but dysregulated` = ctr("g5A", NULL), `B: displaced but regulated` = ctr("g5B", NULL), `C: high on both` = ctr("g5C", NULL),
                   `C versus A` = ctr("g5C", "g5A"), `C versus B` = ctr("g5C", "g5B"))
n5 <- table(A$g5); d5 <- tapply(A$ev, A$g5, sum)
msg("Interactions")
mi <- cox("disp * dys"); sm <- summary(mi)$coefficients; p_cont <- sm["disp:dys", ncol(sm)]; hr_int <- exp(coef(mi)["disp:dys"])
mt <- cox("td * ty"); p_3x3 <- regTermTest(mt, ~td:ty)$p
msg("Ten year mortality")
mp <- cox("g9", "+ strata(sex)"); fit <- suppressMessages(coxph(Surv(t0, t1, ev) ~ g9 + anycd + bmic + smk + edu + strata(sex), data = A, weights = wt))
fit$coefficients <- coef(mp)   # survey weighted coefficients (identical point estimates)
X <- model.matrix(~ g9 + anycd + bmic + smk + edu, A)[, -1]; xbar <- colSums(X * A$wt) / sum(A$wt); cn <- names(coef(fit)); covn <- cn[!grepl("^g9", cn)]
H <- basehaz(fit, centered = FALSE)
invariant(all(c("Female", "Male") %in% sub("^sex=", "", as.character(unique(H$strata)))), "baseline hazards for both sexes")
cum10 <- do.call(rbind, lapply(c("Female", "Male"), function(s) { h <- H[as.character(H$strata) %in% c(s, paste0("sex=", s)), ]; Hat <- function(a) { i <- which(h$time <= a); if (length(i)) h$hazard[max(i)] else 0 }; dH <- Hat(70) - Hat(60)
  do.call(rbind, lapply(levels(A$g9), function(g) { lp <- sum(coef(fit)[covn] * xbar[covn]) + if (g == "D1 Y1") 0 else coef(fit)[paste0("g9", g)]
    data.frame(sex = s, group = g, mort10 = 100 * (1 - exp(-dH * exp(lp)))) })) }))
dec <- list(hidden_risk = contrasts["A: on time but dysregulated", "lo"] > 1, additive = contrasts["C versus A", "lo"] > 1 && contrasts["C versus B", "lo"] > 1,
            independent = p_cont >= 0.05 && p_3x3 >= 0.05)
save_res(list(cuts = list(disp = cd, dys = cy), nine = g9, contrasts = contrasts, n_contrast = n5, deaths_contrast = d5, interaction = c(p_continuous = p_cont, hr_product = unname(hr_int), p_3x3 = p_3x3),
              mort10 = cum10, decisions = dec), "mortality_crossclass")
msg(sprintf("A %.2f (%.2f to %.2f) | B %.2f | C %.2f | C vs A %.2f (%.2f to %.2f) | C vs B %.2f (%.2f to %.2f) | p int %.2f, %.2f",
  contrasts[1, 1], contrasts[1, 2], contrasts[1, 3], contrasts[2, 1], contrasts[3, 1], contrasts[4, 1], contrasts[4, 2], contrasts[4, 3], contrasts[5, 1], contrasts[5, 2], contrasts[5, 3], p_cont, p_3x3))
