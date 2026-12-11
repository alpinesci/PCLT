# =============================================================================
# 53_meno_decomposition.R
# Runs after the KNHANES modules (50 to 52), whose data and results it uses.
# Secondary analysis: decomposition of the menopausal sex axis shift into
# biomarker contributions and mechanism groups.
# Contribution of biomarker j = adjusted difference (status minus menstruating) in the
# units entering the PC1 projection x oriented PC1 loading; contributions sum to the
# total shift. Core panel: E2c model (module 40: ns(age, 3), race, cycle, education,
# income, survey weights). Shared panel: models of modules 51 (NHANES) and 52 (KNHANES).
# Intervals: design based bootstrap, 500 replicates (PSUs within strata; seed b).
# Output: output/results/meno_decomposition.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
GROUPS <- list(`Red cells and iron` = c("LBXHGB", "LBXHCT", "LBXRBCSI", "LBXMCVSI", "LBXMCHSI", "LBXMC", "LBXRDW", "LBDSIRSI"),
  Lipids = c("LBDSCHSI", "LBDHDDSI", "LBDSTRSI"), `Urate and kidney` = c("LBDSUASI", "LBDSCRSI", "LBDSBUSI"), `Liver enzymes` = c("LBXSATSI", "LBXSASSI", "LBXSGTSI", "LBXSAPSI"))
grp_of <- function(v, map = GROUPS) { g <- rep("Other", length(v)); for (k in names(map)) g[v %in% map[[k]]] <- k; g }
R_BOOT <- 500
# generic engine: U = biomarker matrix in projection units, load = oriented loadings, d = data with status, w, psu, strat
engine <- function(U, load, d, rhs, terms, check_total = NULL) {
  coefs <- function(i) { f <- lm(as.formula(paste("U[i, ] ~ status +", rhs)), data = d[i, ], weights = d$w[i]); co <- coef(f); sapply(terms, function(k) co[k, ]) }
  b0 <- coefs(seq_len(nrow(d)))                               # biomarkers x terms
  cl <- split(seq_len(nrow(d)), d$psu_id); st <- tapply(names(cl), d$strat_id[match(names(cl), d$psu_id)], identity)
  B <- lapply(1:R_BOOT, function(b) { set.seed(b); ids <- unlist(lapply(st, function(u) sample(u, length(u), TRUE)), use.names = FALSE); coefs(unlist(cl[ids], use.names = FALSE)) })
  out <- list()
  for (k in terms) { c0 <- b0[, k] * load; cb <- sapply(B, function(x) x[, k] * load); tot0 <- sum(c0); totb <- colSums(cb)
    g <- grp_of(names(load)); gl <- unique(c(names(GROUPS), "Other")); gl <- gl[gl %in% g]
    G0 <- tapply(c0, factor(g, gl), sum); Gb <- apply(cb, 2, function(x) tapply(x, factor(g, gl), sum))
    k14 <- setdiff(gl, "Other"); s14b <- colSums(Gb[k14, , drop = FALSE]) / totb
    out[[k]] <- list(total = tot0, total_ci = quantile(totb, c(.025, .975)),
      biomarker = data.frame(var = names(load), name = CORE_NAMES_ALL[names(load)], group = g, diff = b0[, k], loading = load, contribution = c0, share = 100 * c0 / tot0,
                             lo = apply(cb, 1, quantile, .025), hi = apply(cb, 1, quantile, .975)),
      group = data.frame(group = gl, contribution = as.vector(G0), lo = apply(Gb, 1, quantile, .025), hi = apply(Gb, 1, quantile, .975), share = 100 * as.vector(G0) / tot0,
                         share_lo = 100 * apply(sweep(Gb, 2, totb, "/"), 1, quantile, .025), share_hi = 100 * apply(sweep(Gb, 2, totb, "/"), 1, quantile, .975)),
      groups1to4 = c(share = 100 * sum(G0[k14]) / tot0, lo = 100 * unname(quantile(s14b, .025)), hi = 100 * unname(quantile(s14b, .975))),
      check = if (!is.null(check_total)) c(sum = tot0, reference = check_total[[k]], difference = tot0 - check_total[[k]]) else NULL) }
  out }
CORE_NAMES_ALL <- c(CORE_NAMES, he_alt = "ALT", he_ast = "AST", he_bplt = "Platelets", he_bun = "Urea", he_chol = "Cholesterol", he_crea = "Creatinine", he_hb = "Haemoglobin",
                    he_hba1c = "HbA1c", he_hct = "Haematocrit", he_rbc = "Red cells", he_tg = "Triglycerides", he_wbc = "White cells")
res <- list()
# ---- core panel, NHANES (E2c) ----
msg("Core panel")
AN <- load_der("analysis"); E1 <- load_res("e1"); p <- E1$p; S <- load_der("screen_data"); CV <- load_der("covariates")
U <- scale(AN$Z, p$center, p$scale); colnames(U) <- CORE; rownames(U) <- AN$D$SEQN
d <- AN$D %>% dplyr::select(SEQN, sex, age, cycle, WTMEC2YR, psu, strat, pc1) %>% left_join(S %>% dplyr::select(SEQN, race, edu_c, inc_c, cyc), by = "SEQN") %>%
  left_join(CV %>% dplyr::select(SEQN, meno), by = "SEQN") %>% filter(sex == "Female", age >= 40, age <= 60, meno %in% c("menstruating", "natural", "hysterectomy")) %>%
  mutate(status = relevel(factor(meno), "menstruating"), w = WTMEC2YR / length(unique(AN$D$cycle)), psu_id = paste(cycle, strat, psu), strat_id = paste(cycle, strat))
Uc <- U[as.character(d$SEQN), ]; invariant(max(abs(Uc %*% p$rotation[, 1] - d$pc1)) < 1e-8, "contributions use the same projection as the sex axis position")
E2 <- load_res("menopause")$e2c; ref <- setNames(E2$est[E2$outcome == "pc1"], sub("^st", "status", E2$term[E2$outcome == "pc1"]))
res$core <- engine(Uc, setNames(p$rotation[, 1], CORE), d, "ns(age, 3) + race + cyc + edu_c + inc_c", c("statusnatural", "statushysterectomy"), ref)
# ---- shared panel, NHANES (module 51) ----
msg("Shared panel, NHANES")
NV <- c("LBXSATSI", "LBXSASSI", "LBXPLTSI", "LBDSBUSI", "LBDSCHSI", "LBDSCRSI", "LBXHGB", "LBXGH", "LBXHCT", "LBXRBCSI", "LBDSTRSI", "LBXWBCSI")
D <- AN$D; XN <- std_within(as.matrix(D[, NV]), D$cycle, D$WTMEC2YR); g <- paste(D$sex, D$age); wN <- D$WTMEC2YR / 10
MN <- rowsum(XN * wN, g) / as.vector(rowsum(wN, g)); kk <- do.call(rbind, strsplit(rownames(MN), " ")); pN <- prcomp(MN, scale. = TRUE)
KC <- load_res("knhanes_compare"); s1 <- sign(sum(pN$rotation[, 1] * KC$loadings$NHANES_PC1)); pc1c <- s1 * pN$x[, 1]
d30 <- mean(pc1c[kk[, 1] == "Male" & as.numeric(kk[, 2]) %in% 30:40]) - mean(pc1c[kk[, 1] == "Female" & as.numeric(kk[, 2]) %in% 30:40]); gap12 <- abs(d30)
U12 <- scale(XN, pN$center, pN$scale); colnames(U12) <- NV; load12 <- setNames(sign(d30) * s1 * pN$rotation[, 1], NV)
d12 <- data.frame(SEQN = D$SEQN, sex = D$sex, age = D$age, w = wN, psu = D$psu, strat = D$strat, cycle = D$cycle) %>% left_join(CV %>% dplyr::select(SEQN, meno), by = "SEQN")
keep <- d12$sex == "Female" & d12$age >= 40 & d12$age <= 60 & d12$meno %in% c("menstruating", "natural", "hysterectomy")
d12 <- d12[keep, ] %>% mutate(status = factor(c(menstruating = "Menstruating", natural = "Natural", hysterectomy = "Hysterectomy")[meno], c("Menstruating", "Natural", "Hysterectomy")),
  psu_id = paste(cycle, strat, psu), strat_id = paste(cycle, strat))
N12 <- KC$nhanes12_menopause$shift; ref12 <- setNames(N12$est * gap12 / 100, c("statusNatural", "statusHysterectomy"))
res$shared_nhanes <- engine(U12[keep, ], load12, d12, "ns(age, 3)", c("statusNatural", "statusHysterectomy"), ref12)
# ---- shared panel, KNHANES (module 52) ----
msg("Shared panel, KNHANES")
K <- load_der("knhanes"); KV <- c("he_alt", "he_ast", "he_bplt", "he_bun", "he_chol", "he_crea", "he_hb", "he_hba1c", "he_hct", "he_rbc", "he_tg", "he_wbc")
K <- K %>% group_by(year) %>% mutate(wf = w / sum(w)) %>% ungroup() %>% as.data.frame(); early <- K$year %in% 2010:2013
K$status <- dplyr::case_when(early & K$lw_ms %in% 2 ~ "Menstruating", early & K$lw_mp %in% 3 ~ "Natural", early & K$lw_mp %in% 4 ~ "Surgical",
  K$year >= 2014 & K$lw_ms %in% 2 ~ "Menstruating", K$year >= 2014 & K$lw_ms %in% 5 ~ "Natural", K$year >= 2014 & K$lw_ms %in% 6 ~ "Surgical", TRUE ~ NA_character_)
K$sexl <- ifelse(K$sex == 1, "Male", "Female")
MK <- K %>% group_by(sexl, age) %>% summarise(across(all_of(KV), ~ weighted.mean(.x, wf)), .groups = "drop") %>% arrange(sexl, age); pK <- prcomp(MK[, KV], scale. = TRUE)
d30k <- mean(pK$x[MK$sexl == "Male" & MK$age %in% 30:40, 1]) - mean(pK$x[MK$sexl == "Female" & MK$age %in% 30:40, 1]); gapK <- abs(d30k)
UK <- scale(as.matrix(K[, KV]), pK$center, pK$scale); loadK <- setNames(sign(d30k) * pK$rotation[, 1], KV)
kk2 <- !is.na(K$status) & K$sex == 2 & K$age >= 40 & K$age <= 60
dK <- K[kk2, ] %>% mutate(status = factor(status, c("Menstruating", "Natural", "Surgical")), w = wf, psu_id = paste(year, psu), strat_id = paste(year, kstrata))
KM <- load_res("knhanes_meno"); refK <- setNames(KM$shift$est * gapK / 100, c("statusNatural", "statusSurgical"))
gK <- list(`Red cells and iron` = c("he_hb", "he_hct", "he_rbc"), Lipids = c("he_chol", "he_tg"), `Urate and kidney` = c("he_crea", "he_bun"), `Liver enzymes` = c("he_alt", "he_ast"))
GROUPS_SAVE <- GROUPS; GROUPS <- gK
res$shared_knhanes <- engine(UK[kk2, ], loadK, dK, "ns(age, 3)", c("statusNatural", "statusSurgical"), refK)
GROUPS <- GROUPS_SAVE; gN <- list(`Red cells and iron` = c("LBXHGB", "LBXHCT", "LBXRBCSI"), Lipids = c("LBDSCHSI", "LBDSTRSI"), `Urate and kidney` = c("LBDSCRSI", "LBDSBUSI"), `Liver enzymes` = c("LBXSATSI", "LBXSASSI"))
invariant(all(sapply(c(res$core, res$shared_nhanes, res$shared_knhanes), function(x) abs(x$check["difference"]) < 1e-6)), "biomarker contributions sum to the reported shifts")
save_res(c(res, list(groups = list(core = GROUPS, shared_nhanes = gN, shared_knhanes = gK), gaps = c(core = load_res("menopause")$gap, nhanes12 = gap12, knhanes = gapK))), "meno_decomposition")
for (s in names(res)) for (k in names(res[[s]])) { x <- res[[s]][[k]]; msg(sprintf("%s %s: total %.3f (check diff %.1e) | groups 1 to 4: %.0f%% (%.0f to %.0f)", s, k, x$total, x$check["difference"], x$groups1to4[1], x$groups1to4[2], x$groups1to4[3])) }
