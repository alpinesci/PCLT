# =============================================================================
# 44_electrolyte_check.R
# Secondary analysis: electrolyte check of the menopausal
# sex axis decomposition. (1) Electrolyte differences by cycle and by halves;
# (2) the shift and its decomposition with the sex axis recomputed without the six
# electrolytes; (3) adjustment for examination session and fasting time.
# Output: output/results/electrolyte_check.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
ELEC <- c(Sodium = "LBXSNASI", Osmolality = "LBXSOSSI", Bicarbonate = "LBXSC3SI", Chloride = "LBXSCLSI", Potassium = "LBXSKSI", Calcium = "LBDSCASI")
AN <- load_der("analysis"); D <- AN$D; Z <- AN$Z; S <- load_der("screen_data"); CV <- load_der("covariates")
ses <- get_var("PHDSESN", CYCLES) %>% transmute(SEQN, session = factor(value)); fst <- get_var("PHAFSTHR", CYCLES) %>% transmute(SEQN, fast_h = value)
d <- D %>% dplyr::select(SEQN, sex, age, cycle, WTMEC2YR, psu, strat) %>% left_join(S %>% dplyr::select(SEQN, race, edu_c, inc_c, cyc), by = "SEQN") %>%
  left_join(CV %>% dplyr::select(SEQN, meno), by = "SEQN") %>% left_join(ses, by = "SEQN") %>% left_join(fst, by = "SEQN")
i <- d$sex == "Female" & d$age >= 40 & d$age <= 60 & d$meno %in% c("menstruating", "natural", "hysterectomy")
F <- d[i, ] %>% mutate(status = relevel(factor(meno), "menstruating")); ZF <- Z[i, ]; colnames(ZF) <- CORE
co <- function(dd, y, rhs) { dd$y <- y; dd$ww <- dd$WTMEC2YR / length(unique(dd$cycle)); s <- summary(svyglm(as.formula(paste("y ~ status +", rhs)), design = svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = dd)))$coefficients
  do.call(rbind, lapply(c("statusnatural", "statushysterectomy"), function(k) data.frame(term = k, est = s[k, 1], lo = s[k, 1] - 1.96 * s[k, 2], hi = s[k, 1] + 1.96 * s[k, 2]))) }
BASE <- "ns(age, 3) + race + edu_c + inc_c"
# (1) consistency
msg("Consistency")
sets <- c(setNames(as.list(CYCLES), CYCLES), list(`Discovery cycles` = CYCLES[HALF_A_IDX <- which(CYCLES %in% HALF_A)], `Replication cycles` = setdiff(CYCLES, HALF_A), `1999 to 2008` = EARLY, `2009 to 2018` = setdiff(CYCLES, EARLY), Pooled = CYCLES))
cons <- do.call(rbind, lapply(names(ELEC), function(nm) do.call(rbind, lapply(names(sets), function(sn) { j <- F$cycle %in% sets[[sn]]; rhs <- if (length(sets[[sn]]) > 1) paste(BASE, "+ cyc") else BASE
  r <- tryCatch(co(F[j, ], ZF[j, ELEC[[nm]]], rhs), error = function(e) NULL); if (is.null(r)) NULL else cbind(biomarker = nm, set = sn, n = sum(j), r) }))))
# (3) session and fasting
msg("Session and fasting")
G <- !is.na(F$session) & !is.na(F$fast_h)
adj <- do.call(rbind, lapply(names(ELEC), function(nm) rbind(cbind(biomarker = nm, model = "E2c covariates, complete session and fasting data", co(F[G, ], ZF[G, ELEC[[nm]]], paste(BASE, "+ cyc"))),
  cbind(biomarker = nm, model = "plus session and fasting time", co(F[G, ], ZF[G, ELEC[[nm]]], paste(BASE, "+ cyc + session + ns(fast_h, 3)"))))))
sess_tab <- with(F[G, ], round(100 * prop.table(table(status, session), 1), 1))
# (2) sex axis without electrolytes
msg("Shift without electrolytes")
V <- setdiff(CORE, ELEC); Zx <- Z[, V]; w <- D$WTMEC2YR / 10; g <- paste(D$sex, D$age)
M <- rowsum(Zx * w, g) / as.vector(rowsum(w, g)); p <- prcomp(M, scale. = TRUE); k <- do.call(rbind, strsplit(rownames(M), " "))
s1 <- ifelse(mean(p$x[k[, 1] == "Male", 1]) > mean(p$x[k[, 1] == "Female", 1]), 1, -1); load <- setNames(s1 * p$rotation[, 1], V)
gap <- abs(mean(s1 * p$x[k[, 1] == "Male" & as.numeric(k[, 2]) %in% 30:40, 1]) - mean(s1 * p$x[k[, 1] == "Female" & as.numeric(k[, 2]) %in% 30:40, 1]))
U <- scale(Zx[i, ], p$center, p$scale); F$pc1x <- as.vector(U %*% load)
shift <- co(F, F$pc1x, paste(BASE, "+ cyc")); shift$pct <- 100 * shift$est / gap; shift$pct_lo <- 100 * shift$lo / gap; shift$pct_hi <- 100 * shift$hi / gap
E1 <- load_res("e1"); vexpl <- (p$sdev^2 / sum(p$sdev^2))[1:2]
# decomposition (same engine logic as module 53)
GROUPS <- list(`Red cells and iron` = c("LBXHGB", "LBXHCT", "LBXRBCSI", "LBXMCVSI", "LBXMCHSI", "LBXMC", "LBXRDW", "LBDSIRSI"), Lipids = c("LBDSCHSI", "LBDHDDSI", "LBDSTRSI"),
  `Urate and kidney` = c("LBDSUASI", "LBDSCRSI", "LBDSBUSI"), `Liver enzymes` = c("LBXSATSI", "LBXSASSI", "LBXSGTSI", "LBXSAPSI"))
grp <- rep("Other", length(V)); for (kk in names(GROUPS)) grp[V %in% GROUPS[[kk]]] <- kk; gl <- c(names(GROUPS), "Other")
F$w <- F$WTMEC2YR / length(unique(D$cycle)); F$psu_id <- paste(F$cycle, F$strat, F$psu); F$strat_id <- paste(F$cycle, F$strat)
coefs <- function(ix) { f <- lm(U[ix, ] ~ status + ns(age, 3) + race + cyc + edu_c + inc_c, data = F[ix, ], weights = F$w[ix]); coef(f)[c("statusnatural", "statushysterectomy"), ] }
b0 <- coefs(seq_len(nrow(F))); cl <- split(seq_len(nrow(F)), F$psu_id); st <- tapply(names(cl), F$strat_id[match(names(cl), F$psu_id)], identity)
B <- lapply(1:500, function(b) { set.seed(b); ids <- unlist(lapply(st, function(u) sample(u, length(u), TRUE)), use.names = FALSE); coefs(unlist(cl[ids], use.names = FALSE)) })
dec <- lapply(c(natural = "statusnatural", hysterectomy = "statushysterectomy"), function(tm) { c0 <- b0[tm, ] * load; cb <- sapply(B, function(x) x[tm, ] * load); t0 <- sum(c0); tb <- colSums(cb)
  G0 <- tapply(c0, factor(grp, gl), sum); Gb <- apply(cb, 2, function(x) tapply(x, factor(grp, gl), sum)); s14 <- colSums(Gb[1:4, ]) / tb
  list(total = t0, check = t0 - shift$est[shift$term == tm], group = data.frame(group = gl, share = 100 * as.vector(G0) / t0, lo = 100 * apply(sweep(Gb, 2, tb, "/"), 1, quantile, .025), hi = 100 * apply(sweep(Gb, 2, tb, "/"), 1, quantile, .975)),
       groups1to4 = c(share = 100 * sum(G0[1:4]) / t0, lo = 100 * unname(quantile(s14, .025)), hi = 100 * unname(quantile(s14, .975))),
       biomarker = data.frame(var = V, name = CORE_NAMES[V], group = grp, contribution = c0, share = 100 * c0 / t0)) })
invariant(all(abs(sapply(dec, `[[`, "check")) < 1e-6), "decomposition without electrolytes sums to its shift")
save_res(list(consistency = cons, session = adj, session_table = sess_tab, n_session = sum(G), shift = shift, gap = gap, variance = vexpl, r_pc1 = cor(F$pc1x, D$pc1[i]), decomposition = dec), "electrolyte_check")
msg(sprintf("Shift without electrolytes: natural %.1f%% of gap (%.1f to %.1f); groups 1 to 4 %.0f%%", shift$pct[1], shift$pct_lo[1], shift$pct_hi[1], dec$natural$groups1to4[1]))
