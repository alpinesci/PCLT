# =============================================================================
# 33_footprint_sex.R
# Secondary analysis: exposure footprints by life stage,
# by sex and with menopausal status, for the 16 Tier 1 associations with a significant
# life stage interaction (cotinine 3 ng/mL excluded). Model as in module 31.
#  (0) pooled, as published (reproduction check: 13 meet the rule)
#  (1) males; (2) females; (3) females adjusted for menopausal status;
#  (4) secondary: females in Sexual Convergence, exposure by menopausal status
#      (natural menopause versus menstruating)
#  three way interaction exposure x stage x sex (pooled model)
# Variability adjustment: outcomes standardised within stage within sex (versions 1 to
# 4 and the three way test); within stage across sexes for the reproduction check.
# Output: output/results/footprint_sex.rds (aggregated)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
D <- load_der("screen_data"); CV <- load_der("covariates"); F31 <- load_res("screen_followup")
D <- D %>% left_join(CV %>% dplyr::select(SEQN, meno), by = "SEQN")
D$stage <- cut(D$age, STAGE_BOUNDS, labels = c("EA", "SD", "SC", "LA"))
D$meno_f <- factor(ifelse(D$sex == "Female", ifelse(is.na(D$meno), "na", D$meno), "male"))
sig <- Filter(function(o) o$tier == 1 && !is.null(o$stage) && o$stage$p < 0.05 && o$exposure != "t1_cot_active3", F31$followup)
invariant(length(sig) == 16, "16 stage dependent associations (cotinine 3 ng/mL excluded)")
wsd <- function(v, w) { m <- sum(v * w) / sum(w); sqrt(sum((v - m)^2 * w) / sum(w)) }
zstd <- function(y, by) { z <- rep(NA, nrow(D)); for (k in unique(by)) { i <- by == k & !is.na(D[[y]]); w <- D$WTMEC2YR[i]; m <- sum(D[[y]][i] * w) / sum(w); z[i] <- (D[[y]][i] - m) / wsd(D[[y]][i], w) }; z }
for (y in c("disp", "dys", "sexshift")) { D[[paste0(y, "_z")]] <- zstd(y, as.character(D$stage)); D[[paste0(y, "_zs")]] <- zstd(y, paste(D$stage, D$sex)) }

covs <- function(x, pooled, extra = NULL) { cv <- c(if (pooled) "ns(age,4)*sex" else "ns(age,4)", "race", "cyc"); if (!x %in% c("t1_low_income", "t1_low_edu")) cv <- c(cv, "edu_c", "inc_c"); paste(c(cv, extra), collapse = "+") }
des <- function(d) { d$ww <- d$WTMEC2YR / length(unique(D$cycle)); svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = d) }
stagefit <- function(d, x, y, pooled, extra = NULL) {
  d <- d[!is.na(d[[x]]) & !is.na(d[[y]]) & !is.na(d$WTMEC2YR) & d$WTMEC2YR > 0, ]; d$st <- droplevels(d$stage); ds <- des(d); cv <- covs(x, pooled, extra)
  m <- svyglm(as.formula(paste(y, "~", x, "* st +", cv)), design = ds); p <- regTermTest(m, as.formula(paste0("~", x, ":st")))$p
  m2 <- svyglm(as.formula(paste(y, "~ st +", x, ": st +", cv)), design = ds); cf <- summary(m2)$coefficients; k <- grep(paste0(":", x, "$|^st.*:", x), rownames(cf))
  r <- list(p = as.numeric(p), stage = sub("^st", "", sub(":.*", "", rownames(cf)[k])), est = cf[k, 1], se = cf[k, 2], vcov = vcov(m2)[k, k], n = nrow(d))
  dif <- function(a, b) { if (!all(c(a, b) %in% r$stage)) return(c(NA, NA, NA)); cvv <- setNames(rep(0, length(r$stage)), r$stage); cvv[a] <- 1; cvv[b] <- -1
    e <- sum(cvv * r$est); se <- sqrt(drop(t(cvv) %*% r$vcov %*% cvv)); c(e, e - 1.96 * se, e + 1.96 * se) }
  r$SC_SD <- dif("SC", "SD"); r$LA_SD <- dif("LA", "SD"); r }
three_way <- function(x, y) { d <- D[!is.na(D[[x]]) & !is.na(D[[y]]), ]; d$st <- droplevels(d$stage)
  m <- svyglm(as.formula(paste(y, "~", x, "* st * sex +", covs(x, TRUE))), design = des(d)); as.numeric(regTermTest(m, as.formula(paste0("~", x, ":st:sex")))$p) }
sc_meno <- function(x, y) { d <- D[D$sex == "Female" & D$stage == "SC" & D$meno %in% c("menstruating", "natural") & !is.na(D[[x]]) & !is.na(D[[y]]), ]; d$mn <- relevel(factor(d$meno), "menstruating")
  if (length(unique(d[[x]])) < 2) return(NULL); cv <- covs(x, FALSE)
  m <- svyglm(as.formula(paste(y, "~", x, "* mn +", cv)), design = des(d)); s <- summary(m)$coefficients; ki <- paste0(x, ":mnnatural")
  m2 <- svyglm(as.formula(paste(y, "~ mn +", x, ": mn +", cv)), design = des(d)); s2 <- summary(m2)$coefficients; k2 <- grep(paste0(":", x, "$|", x, ":"), rownames(s2))
  data.frame(status = sub("^mn", "", sub(":.*", "", sub(paste0(x, ":"), "", rownames(s2)[k2]))), est = s2[k2, 1], lo = s2[k2, 1] - 1.96 * s2[k2, 2], hi = s2[k2, 1] + 1.96 * s2[k2, 2],
             p_interaction = if (ki %in% rownames(s)) s[ki, 4] else NA, n = c(sum(d$mn == "menstruating"), sum(d$mn == "natural"))) }

res <- list()
for (o in sig) { x <- o$exposure; y <- o$outcome; key <- paste(x, y); msg("Footprint by sex:", key)
  res[[key]] <- list(exposure = x, outcome = y, direction = sign(o$loo$est[o$loo$version == "full"]),
    pooled = stagefit(D, x, paste0(y, "_z"), TRUE),
    male = stagefit(D[D$sex == "Male", ], x, paste0(y, "_zs"), FALSE),
    female = stagefit(D[D$sex == "Female", ], x, paste0(y, "_zs"), FALSE),
    female_meno = stagefit(D[D$sex == "Female", ], x, paste0(y, "_zs"), FALSE, "meno_f"),
    p_three_way = tryCatch(three_way(x, paste0(y, "_zs")), error = function(e) NA),
    sc_meno = tryCatch(sc_meno(x, paste0(y, "_zs")), error = function(e) NULL)) }

# grows() and passes() are defined for adverse (positive) associations; only these are kept below (S$adverse)
grows <- function(r) any(c(r$SC_SD[1], r$LA_SD[1]) > 0, na.rm = TRUE)
passes <- function(r) isTRUE((r$SC_SD[1] > 0 && r$SC_SD[2] > 0) || (r$LA_SD[1] > 0 && r$LA_SD[2] > 0))
S <- do.call(rbind, lapply(res, function(r) data.frame(exposure = r$exposure, outcome = r$outcome, adverse = r$direction > 0,
  pooled_grows = grows(r$pooled), pooled_passes = passes(r$pooled), male_grows = grows(r$male), male_passes = passes(r$male), male_stage_p = r$male$p,
  female_grows = grows(r$female), female_passes = passes(r$female), female_meno_grows = grows(r$female_meno), female_meno_passes = passes(r$female_meno),
  p_three_way = r$p_three_way, male_SC_SD = r$male$SC_SD[1], male_SC_SD_lo = r$male$SC_SD[2], male_LA_SD = r$male$LA_SD[1], male_LA_SD_lo = r$male$LA_SD[2],
  female_SC_SD = r$female$SC_SD[1], female_SC_SD_lo = r$female$SC_SD[2], female_LA_SD = r$female$LA_SD[1], female_LA_SD_lo = r$female$LA_SD[2],
  female_meno_SC_SD = r$female_meno$SC_SD[1], female_meno_SC_SD_lo = r$female_meno$SC_SD[2], female_meno_LA_SD = r$female_meno$LA_SD[1], female_meno_LA_SD_lo = r$female_meno$LA_SD[2])))
S$accumulation <- S$adverse & (S$male_passes | (!is.na(S$p_three_way) & S$p_three_way >= 0.05))
A <- S[S$adverse, ]
invariant(sum(A$pooled_passes) == 13 && nrow(A) == 15, "pooled reproduction: 13 of the 15 adverse associations meet the rule")
counts <- c(adverse = nrow(A), pooled_grows = sum(A$pooled_grows), pooled_passes = sum(A$pooled_passes), male_grows = sum(A$male_grows), male_passes = sum(A$male_passes),
  female_grows = sum(A$female_grows), female_passes = sum(A$female_passes), female_meno_grows = sum(A$female_meno_grows), female_meno_passes = sum(A$female_meno_passes),
  three_way_below_05 = sum(A$p_three_way < 0.05, na.rm = TRUE), accumulation = sum(A$accumulation))
save_res(list(models = res, summary = S, counts = counts), "footprint_sex")
msg(paste(names(counts), counts, collapse = " | "))
