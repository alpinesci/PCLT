# =============================================================================
# 45_meno_offplane.R
# Secondary analysis: is the menopausal shift coordinated?
# Off plane dysregulation (pooled core panel): deviation from the age and sex mean profile with the PC1 and PC2
# directions removed, log Mahalanobis distance, standardised. Variant: reference built
# from menstruating females 40 to 60 (loess smoothed mean over age; covariance of their
# residuals; standardised to them). Model: E2c.
# Output: output/results/meno_offplane.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
AN <- load_der("analysis"); D <- AN$D; E1 <- load_res("e1"); p <- E1$p; S <- load_der("screen_data"); CV <- load_der("covariates")
Zi <- scale(AN$Z, p$center, p$scale); R <- p$rotation[, 1:2]; w <- D$WTMEC2YR / 10; g <- paste(D$sex, D$age)
M <- rowsum(Zi * w, g) / as.vector(rowsum(w, g)); Dv <- Zi - M[g, ]
proj_out <- function(X) X - (X %*% R) %*% t(R)
mah <- function(X, wt, Xref = X, wref = wt) { S <- cov.wt(Xref, wt = wref / sum(wref)); e <- eigen(S$cov, symmetric = TRUE); k <- e$values > 1e-8 * max(e$values)
  Si <- e$vectors[, k] %*% diag(1 / e$values[k]) %*% t(e$vectors[, k]); dz <- sweep(X, 2, S$center); list(y = log(rowSums((dz %*% Si) * dz)), rank = sum(k)) }
Dp <- proj_out(Dv); m0 <- mah(Dp, w); off <- (m0$y - mean(m0$y)) / sd(m0$y)
d <- D %>% dplyr::select(SEQN, sex, age, cycle, WTMEC2YR, psu, strat, dys) %>% mutate(off = off) %>% left_join(S %>% dplyr::select(SEQN, race, edu_c, inc_c, cyc), by = "SEQN") %>% left_join(CV %>% dplyr::select(SEQN, meno), by = "SEQN")
i <- d$sex == "Female" & d$age >= 40 & d$age <= 60 & d$meno %in% c("menstruating", "natural", "hysterectomy")
F <- d[i, ] %>% mutate(status = relevel(factor(meno), "menstruating"))
# menstruating reference variant
mi <- F$meno == "menstruating"; ZF <- Zi[i, ]; wF <- F$WTMEC2YR / 10
ref <- sapply(colnames(ZF), function(v) { dd <- data.frame(y = ZF[mi, v], age = F$age[mi]); predict(loess(y ~ age, dd, weights = wF[mi], span = 0.75), data.frame(age = F$age)) })
DpM <- proj_out(ZF - ref); mm <- mah(DpM, wF, DpM[mi, ], wF[mi]); F$off_mens <- (mm$y - weighted.mean(mm$y[mi], wF[mi])) / sqrt(Hmisc_wvar <- sum(wF[mi] * (mm$y[mi] - weighted.mean(mm$y[mi], wF[mi]))^2) / sum(wF[mi]))
co <- function(y) { F$y <- y; F$ww <- F$WTMEC2YR / length(unique(D$cycle)); s <- summary(svyglm(y ~ status + ns(age, 3) + race + cyc + edu_c + inc_c, design = svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = F)))$coefficients
  do.call(rbind, lapply(c("statusnatural", "statushysterectomy"), function(k) data.frame(term = k, est = s[k, 1], lo = s[k, 1] - 1.96 * s[k, 2], hi = s[k, 1] + 1.96 * s[k, 2], p = s[k, 4]))) }
est <- rbind(cbind(outcome = "Standard dysregulation (whole population)", co(F$dys)), cbind(outcome = "Off plane dysregulation (age and sex reference)", co(F$off)),
             cbind(outcome = "Off plane dysregulation (menstruating reference)", co(F$off_mens)))
save_res(list(estimates = est, n = table(F$status), rank = c(population = m0$rank, menstruating = mm$rank), cor_off_dys = cor(off, D$dys)), "meno_offplane")
msg("Off plane, natural menopause:", sprintf("%.3f (%.3f to %.3f)", est$est[3], est$lo[3], est$hi[3]))
