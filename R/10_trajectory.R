# =============================================================================
# 10_trajectory.R
# E1: pooled reference trajectory on the 40 analyte core panel.
#  - complete cases on the core panel, ages 12 to 79, ten cycles
#  - biomarkers standardised within cycle (survey weighted)
#  - survey weighted means for each single year of age and sex (136 cells),
#    examination weights divided by 10 (ten pooled cycles)
#  - PCA of the cell means (centred and scaled); PC1 oriented so that males are
#    positive (sex axis), PC2 so that it increases with age (ageing axis)
#  - variance decomposition, male and female distance and its breakpoints (BIC)
#  - agreement of each single cycle with the pooled trajectory (Procrustes)
#  - individual measures: displacement (PC2 residual from the loess smoothed
#    trajectory of the same sex, toward older states, per SD), sex axis shift
#    (PC1 residual toward the other sex, per SD) and dysregulation (log
#    Mahalanobis distance of the whole profile from the weighted population mean,
#    standardised)
# Output: output/results/e1.rds (measures, cell means, PCA) ; output/derived/analysis.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
D <- load_der("core40")
D <- D[complete.cases(D[, CORE]) & D$WTMEC2YR > 0, ]
D$w <- D$WTMEC2YR / 10
Z <- std_within(as.matrix(D[, CORE]), D$cycle, D$WTMEC2YR)

cellmeans <- function(Zm, sex, age, w) {
  g <- paste(sex, age); r <- rowsum(Zm * w, g) / as.vector(rowsum(w, g)); k <- do.call(rbind, strsplit(rownames(r), " "))
  data.frame(sex = k[, 1], age = as.numeric(k[, 2]), r, check.names = FALSE)
}
C <- cellmeans(Z, D$sex, D$age, D$w); C <- C[order(C$sex, C$age), ]
p <- prcomp(C[, CORE], center = TRUE, scale. = TRUE); ve <- p$sdev^2 / sum(p$sdev^2)
C$PC1 <- p$x[, 1]; C$PC2 <- p$x[, 2]
if (coef(lm(PC2 ~ age, C))[2] < 0) { C$PC2 <- -C$PC2; p$rotation[, 2] <- -p$rotation[, 2] }
if (mean(C$PC1[C$sex == "Male"]) < mean(C$PC1[C$sex == "Female"])) { C$PC1 <- -C$PC1; p$rotation[, 1] <- -p$rotation[, 1] }
C$n <- as.vector(table(paste(D$sex, D$age))[paste(C$sex, C$age)])

vdec <- function(y) { a <- anova(lm(y ~ ns(age, 4) + sex + ns(age, 4):sex, C)); ss <- a$`Sum Sq`; setNames(100 * ss / sum(ss), c("age", "sex", "interaction", "residual")) }
decomp <- rbind(PC1 = vdec(C$PC1), PC2 = vdec(C$PC2))

M <- C[C$sex == "Male", ]; F <- C[C$sex == "Female", ]
dist <- data.frame(age = M$age, d = sqrt(ve[1] * (M$PC1 - F$PC1)^2 + ve[2] * (M$PC2 - F$PC2)^2))
bic <- seg_bic(lm(d ~ age, dist), 1:7)
s3 <- seg_best(lm(d ~ age, dist), 3, c(17.7, 44.3, 54.6))
s4 <- seg_best(lm(d ~ age, dist), 4, c(17.7, 44.3, 55.2, 73))

# single cycle agreement with the pooled trajectory (shape only, after within cycle standardisation)
cyc_agree <- do.call(rbind, lapply(CYCLES, function(cy) {
  i <- D$cycle == cy; Cc <- cellmeans(Z[i, ], D$sex[i], D$age[i], D$WTMEC2YR[i]); Cc <- Cc[order(Cc$sex, Cc$age), ]
  X <- scale(as.matrix(Cc[, CORE]), p$center, p$scale) %*% p$rotation[, 1:2]
  do.call(rbind, lapply(c("Female", "Male"), function(s) { a <- Cc$age[Cc$sex == s]; ref <- C[C$sex == s & C$age %in% a, c("PC1", "PC2")]
    data.frame(cycle = cy, sex = s, r = protest(ref, X[Cc$sex == s, ], permutations = 0)$t0,
               PC1 = I(list(X[Cc$sex == s, 1])), PC2 = I(list(X[Cc$sex == s, 2])), age = I(list(a))) }))
}))

# individual measures
Zi <- scale(Z, p$center, p$scale) %*% p$rotation[, 1:2]
gr <- function(s, k) { x <- C[C$sex == s, ]; predict(loess(as.formula(paste(k, "~ age")), x, weights = n, span = .5), data.frame(age = 12:79)) }
g1 <- g2 <- numeric(nrow(D)); for (s in c("Male", "Female")) { i <- D$sex == s; g1[i] <- gr(s, "PC1")[D$age[i] - 11]; g2[i] <- gr(s, "PC2")[D$age[i] - 11] }
r2 <- Zi[, 2] - g2; r1 <- (Zi[, 1] - g1) * ifelse(D$sex == "Female", 1, -1)
D$disp <- r2 / sd(r2); D$sexshift <- r1 / sd(r1); D$pc1 <- Zi[, 1]; D$pc2 <- Zi[, 2]
S <- cov.wt(Z, wt = D$w / sum(D$w)); e <- eigen(S$cov, symmetric = TRUE); Sinv <- e$vectors %*% diag(1 / e$values) %*% t(e$vectors)
dz <- sweep(Z, 2, S$center); md <- log(rowSums((dz %*% Sinv) * dz)); D$dys <- (md - mean(md)) / sd(md)

invariant(nrow(D) == 59866, "59,866 participants in the trajectory")
invariant(which.min(bic) == 3, "BIC selects three boundaries")
invariant(isTRUE(all.equal(round(sort(s3$psi[, 2]), 1), c(17.7, 44.3, 54.6), check.attributes = FALSE)), "boundaries 17.7, 44.3, 54.6")
save_der(list(D = D, Z = Z), "analysis")
save_res(list(C = C, p = p, ve = ve, decomp = decomp, dist = dist, bic = bic, b3 = sort(s3$psi[, 2]), b4 = sort(s4$psi[, 2]),
              fit3 = fitted(s3), cyc_agree = cyc_agree, n = nrow(D), cor_disp_dys = cor(D$disp, D$dys),
              r2_dys_agesex = summary(lm(dys ~ ns(age, 3) * sex, D))$r.squared), "e1")
msg(sprintf("n %d | PC1 %.1f%% PC2 %.1f%% | BIC choice %d | 3 boundaries %s | r(disp,dys) %.2f",
            nrow(D), 100 * ve[1], 100 * ve[2], which.min(bic), paste(round(sort(s3$psi[, 2]), 1), collapse = ", "), cor(D$disp, D$dys)))
