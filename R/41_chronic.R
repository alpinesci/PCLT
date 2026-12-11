# =============================================================================
# 41_chronic.R
# Chronic disease and population level subsets (pooled core panel).
# For a subset S (for example, the chronic disease free population) the loess
# smoothed trajectory is compared with 200 random subsamples of a sampling frame
# with the same number of participants in every age and sex cell (size matched
# nulls); intervals from 200 bootstraps of the subset minus the nulls.
# Measures per age band and sex: Age Gap matched in the plane of both axes, Age Gap
# matched on the ageing axis alone, mean displacement (SD), cumulative distance,
# male and female distance; plus the local slope of the reference ageing axis
# (Age Gap rule: years reported only where the two Age Gaps agree within their
# paired interval and the slope is at least 0.05 per year).
# Analyses: chronic disease free (all ages); Test 1 menopause masking (females 45 to
# 64 by status, matched within status); Test 2 disease mix (cardiometabolic, without
# arthritis); population subsets (not obese, never smokers, not depressed);
# condition prevalence by sex at 45 to 64.
# Output: output/results/chronic.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
AN <- load_der("analysis"); D <- AN$D; Z <- AN$Z; E1 <- load_res("e1"); p <- E1$p; pv <- E1$ve[1:2]
CV <- load_der("covariates")
D <- D %>% left_join(CV %>% dplyr::select(SEQN, arth, cvd, stroke, copd, cancer, diab, ncond, meno, SMQ020, phq9), by = "SEQN")
D <- D %>% left_join(load_der("obesity_flag"), by = "SEQN")
D$cell <- paste(D$sex, D$age); cells <- sort(unique(D$cell))
traj <- function(idx) { g <- factor(D$cell[idx], levels = cells); w <- D$w[idx]; M <- rowsum(Z[idx, ] * w, g, reorder = TRUE) / as.vector(rowsum(w, g, reorder = TRUE))
  C <- scale(M, p$center, p$scale) %*% p$rotation[, 1:2]; k <- do.call(rbind, strsplit(rownames(M), " "))
  d <- data.frame(sex = k[, 1], age = as.numeric(k[, 2]), PC1 = C[, 1], PC2 = C[, 2], n = as.vector(table(g)[rownames(M)]))
  do.call(rbind, lapply(unique(d$sex[d$n > 0]), function(s) { x <- d[d$sex == s & d$n > 0, ]; a <- min(x$age):max(x$age)
    data.frame(sex = s, age = a, s1 = predict(loess(PC1 ~ age, x, weights = n, span = .5), data.frame(age = a)), s2 = predict(loess(PC2 ~ age, x, weights = n, span = .5), data.frame(age = a))) })) }
REF <- traj(seq_len(nrow(D))); ga <- seq(12, 79, .1)
G <- lapply(split(REF, REF$sex), function(r) list(g1 = approx(r$age, r$s1, ga)$y, g2 = approx(r$age, r$s2, ga)$y))
stats <- function(idx, bands, labs) { T <- traj(idx); out <- c()
  for (s in unique(T$sex)) { t <- T[T$sex == s, ]; g <- G[[s]]
    mp <- sapply(seq_len(nrow(t)), function(i) ga[which.min(pv[1] * (g$g1 - t$s1[i])^2 + pv[2] * (g$g2 - t$s2[i])^2)]) - t$age
    ma <- sapply(seq_len(nrow(t)), function(i) ga[which.min((g$g2 - t$s2[i])^2)]) - t$age
    b <- cut(t$age, bands, labels = labs); i2 <- idx[D$sex[idx] == s]; bi <- cut(D$age[i2], bands, labels = labs)
    dm <- tapply(seq_along(i2), bi, function(j) weighted.mean(D$disp[i2[j]], D$w[i2[j]]))
    cum <- cumsum(c(0, sqrt(pv[1] * diff(t$s1)^2 + pv[2] * diff(t$s2)^2)))
    out <- c(out, setNames(tapply(mp, b, mean), paste(s, "plane", labs)), setNames(tapply(ma, b, mean), paste(s, "axis", labs)), setNames(dm, paste(s, "disp", labs)),
             setNames(cum[match(c(40, 50, 60, 70, 79), t$age)], paste(s, "cum", c(40, 50, 60, 70, 79)))) }
  if (all(c("Male", "Female") %in% T$sex)) { M <- T[T$sex == "Male", ]; F <- T[T$sex == "Female", ]; a <- intersect(M$age, F$age); M <- M[M$age %in% a, ]; F <- F[F$age %in% a, ]
    out <- c(out, setNames(tapply(sqrt(pv[1] * (M$s1 - F$s1)^2 + pv[2] * (M$s2 - F$s2)^2), cut(M$age, bands, labels = labs), mean), paste("dimorph", labs))) }
  out }
runA <- function(S, frame, bands, labs, seed, R = 200) { set.seed(seed)
  cS <- table(factor(D$cell[S], levels = cells)); fr <- split(frame, factor(D$cell[frame], levels = cells)); sb <- split(S, factor(D$cell[S], levels = cells))
  obs <- stats(S, bands, labs)
  nul <- t(sapply(1:R, function(i) stats(unlist(mapply(function(ix, k) if (k > 0) ix[sample.int(length(ix), k)] else integer(0), fr, cS)), bands, labs)))
  bts <- t(sapply(1:R, function(i) stats(unlist(lapply(sb, function(ix) if (length(ix)) ix[sample.int(length(ix), replace = TRUE)] else integer(0))), bands, labs)))
  m <- apply(nul, 2, median, na.rm = TRUE); list(obs = obs, est = obs - m, rep = bts - nul, n = length(S)) }
B5 <- c(11, 29, 44, 54, 64, 79); L5 <- c("12-29", "30-44", "45-54", "55-64", "65-79"); B2 <- c(44, 54, 64); L2 <- c("45-54", "55-64")
slope <- sapply(c("Female", "Male"), function(s) { r <- REF[REF$sex == s, ]; tapply(c(NA, diff(r$s2)), cut(r$age, B5, labels = L5), mean, na.rm = TRUE) })
all <- seq_len(nrow(D)); a4564 <- which(D$age >= 45 & D$age <= 64); res <- list()
todo <- list(free = list(S = which(D$ncond == 0), F = all, b = B5, l = L5, seed = 11),
  menstruating = list(S = which(D$sex == "Female" & D$age >= 45 & D$age <= 64 & D$meno %in% "menstruating" & D$ncond == 0), F = which(D$sex == "Female" & D$age >= 45 & D$age <= 64 & D$meno %in% "menstruating"), b = B2, l = L2, seed = 15),
  natural = list(S = which(D$sex == "Female" & D$age >= 45 & D$age <= 64 & D$meno %in% "natural" & D$ncond == 0), F = which(D$sex == "Female" & D$age >= 45 & D$age <= 64 & D$meno %in% "natural"), b = B2, l = L2, seed = 16),
  cardiometabolic = list(S = intersect(a4564, which(!(D$diab | D$cvd | D$stroke))), F = a4564, b = B2, l = L2, seed = 12),
  no_arthritis = list(S = intersect(a4564, which(!(D$cvd | D$stroke | D$copd | D$cancer | D$diab))), F = a4564, b = B2, l = L2, seed = 13),
  full_4564 = list(S = intersect(a4564, which(D$ncond == 0)), F = a4564, b = B2, l = L2, seed = 14),
  not_obese = list(S = which(D$obesity %in% 0), F = all, b = B5, l = L5, seed = 21),
  never_smokers = list(S = which(D$age >= 18 & D$SMQ020 %in% 2), F = all, b = B5, l = L5, seed = 21),
  not_depressed_phq5 = list(S = which(D$age >= 18 & !is.na(D$phq9) & D$phq9 < 5), F = which(D$cycle %in% CYCLES[4:10]), b = B5, l = L5, seed = 21),
  not_depressed_phq10 = list(S = which(D$age >= 18 & !is.na(D$phq9) & D$phq9 < 10), F = which(D$cycle %in% CYCLES[4:10]), b = B5, l = L5, seed = 21))
chunk_dir <- file.path(DIR$results, "chunks_chronic"); dir.create(chunk_dir, showWarnings = FALSE)
for (k in names(todo)) { fn <- file.path(chunk_dir, paste0(k, ".rds")); if (file.exists(fn)) { res[[k]] <- readRDS(fn); next }
  msg("Subset", k); t <- todo[[k]]; res[[k]] <- runA(t$S, t$F, t$b, t$l, t$seed); saveRDS(res[[k]], fn) }
A <- D[D$age >= 45 & D$age <= 64, ]
prev <- sapply(c("arth", "cvd", "stroke", "copd", "cancer", "diab"), function(k) c(Female = with(A[A$sex == "Female", ], weighted.mean(get(k), w)), Male = with(A[A$sex == "Male", ], weighted.mean(get(k), w))))
mens_size <- with(D[D$sex == "Female" & D$age >= 45 & D$age <= 64 & D$meno %in% "menstruating", ], table(cut(age, B2, labels = L2), ncond == 0))
save_res(list(results = res, slope = slope, prevalence_4564 = prev, menstruating_sizes = mens_size), "chronic")
msg("Chronic disease free, 65 to 79, Age Gap (plane):", paste(round(res$free$est[c("Female plane 65-79", "Male plane 65-79")], 1), collapse = ", "))
