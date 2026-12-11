# =============================================================================
# 03_assay_check.R
# E0: coverage of the 40 core analytes by cycle, comparability across cycles
# (standardised cycle means; adjacent steps above 0.2 SD flagged), and validity
# of the core panel against the 54 analyte panel in 2013 to 2016.
# Output: output/results/e0_assay.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
D <- load_der("core40")

# coverage: share of examined participants aged 12 to 79 with a value, by cycle
coverage <- sapply(CORE, function(v) tapply(!is.na(D[[v]]), D$cycle, mean))

# standardised cycle means (direct standardisation to the pooled sex by age band structure;
# log scale for right skewed analytes), in pooled SD units; steps between adjacent cycles
D$str <- paste(D$sex, cut(D$age, c(11, 19, 29, 39, 49, 59, 69, 79)))
share <- tapply(D$WTMEC2YR, D$str, sum); share <- share / sum(share)
steps <- t(sapply(CORE, function(v) {
  x <- D[!is.na(D[[v]]) & D$WTMEC2YR > 0, c("cycle", "str", "WTMEC2YR", v)]
  y <- x[[v]]; if (all(y > 0) && mean((y - mean(y))^3) / sd(y)^3 > 1) y <- log(y)
  m <- weighted.mean(y, x$WTMEC2YR); s <- sqrt(weighted.mean((y - m)^2, x$WTMEC2YR))
  cm <- sapply(CYCLES, function(cy) { j <- x$cycle == cy; sm <- tapply(y[j] * x$WTMEC2YR[j], x$str[j], sum) / tapply(x$WTMEC2YR[j], x$str[j], sum)
    sum(sm[names(share)] * share, na.rm = TRUE) / sum(share[names(sm)], na.rm = TRUE) })
  diff((cm - m) / s)
}))
colnames(steps) <- paste(substr(CYCLES[-10], 3, 4), substr(CYCLES[-1], 3, 4), sep = "/")
stable <- rownames(steps)[apply(abs(steps) <= 0.2, 1, all)]

# validity: core panel versus 54 analyte panel, 2013 to 2016 (weighted age and sex means, PCA)
V54 <- c("LBXVD2MS","LBXVD3MS","LBXSF3SI","LBXSF5SI","LBXSATSI","LBDSALSI","LBXSAPSI","LBXSASSI","LBDBANO","LBXSC3SI","LBDSBUSI","LBXSCLSI",
         "LBDSCHSI","LBXSCK","LBDSCRSI","LBDHDDSI","LBDEONO","LBXVE3MS","LBXEST","LBDSGLSI","LBXSF2SI","LBXSGTSI","LBDSGBSI","LBXGH","LBXHCT",
         "LBXHGB","LBDSIRSI","LBXSLDSI","LBDLYMNO","LBXMC","LBXMCHSI","LBXMCVSI","LBXMPSI","LBXSF6SI","LBDMONO","LBXSOSSI","LBDSPHSI","LBXPLTSI",
         "LBXSKSI","LBDRFOSI","LBXRBCSI","LBXRDW","LBDNENO","LBDFOTSI","LBXSHBG","LBXSNASI","LBXTST","LBXSF4SI","LBDSTBSI","LBDSCASI","LBDSTPSI",
         "LBDSTRSI","LBDSUASI","LBXWBCSI")   # the 54 analyte panel of the 2013 to 2016 analysis
C16 <- CYCLES[8:9]; S <- D[D$cycle %in% C16, c("SEQN","cycle","sex","age","WTMEC2YR", CORE)]
for (v in setdiff(V54, CORE)) { x <- get_var(v, C16); S[[v]] <- x$value[match(S$SEQN, x$SEQN)] }
traj2 <- function(vars) {
  x <- S[complete.cases(S[, vars]), ]; g <- paste(x$sex, x$age); w <- x$WTMEC2YR / 2
  M <- rowsum(as.matrix(x[, vars]) * w, g) / as.vector(rowsum(w, g)); p <- prcomp(M, scale. = TRUE)
  k <- do.call(rbind, strsplit(rownames(M), " ")); list(n = nrow(x), ve = p$sdev^2 / sum(p$sdev^2),
    P = data.frame(sex = k[, 1], age = as.numeric(k[, 2]), PC1 = p$x[, 1], PC2 = p$x[, 2])) }
T54 <- traj2(V54); T40 <- traj2(CORE)
bpts <- function(T) { P <- T$P; m <- P[P$sex == "Male", ]; f <- P[P$sex == "Female", ]; m <- m[order(m$age), ]; f <- f[order(f$age), ]
  d <- data.frame(age = m$age, d = sqrt(T$ve[1] * (m$PC1 - f$PC1)^2 + T$ve[2] * (m$PC2 - f$PC2)^2))
  seg_psi(seg_best(lm(d ~ age, d), 3, c(17, 44, 55)), 3) }
align <- function(a, b) { for (k in c("PC1", "PC2")) if (cor(a[[k]], b[[k]]) < 0) b[[k]] <- -b[[k]]; b }
T40$P <- align(T54$P, T40$P)
validity <- list(n54 = T54$n, n40 = T40$n, ve54 = T54$ve[1:2], ve40 = T40$ve[1:2],
  procrustes = sapply(c("Female", "Male"), function(s) protest(T54$P[T54$P$sex == s, 3:4], T40$P[T40$P$sex == s, 3:4], permutations = 0)$t0),
  cor_pc = c(PC1 = cor(T54$P$PC1, T40$P$PC1), PC2 = cor(T54$P$PC2, T40$P$PC2)), boundaries = rbind(panel54 = bpts(T54), core40 = bpts(T40)))
invariant(length(stable) == 14, "14 assay stable analytes")
invariant(T54$n == 10585 && T40$n == 12044, "validity samples 10,585 and 12,044")
save_res(list(coverage = coverage, steps = steps, stable = stable, validity = validity), "e0_assay")
msg("Stable analytes:", length(stable), "| Procrustes 40 vs 54:", paste(round(validity$procrustes, 3), collapse = ", "))
