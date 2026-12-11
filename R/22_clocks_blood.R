# =============================================================================
# 22_clocks_blood.R
# Blood chemistry clocks relative to displacement and dysregulation, adults 20 to 79.
#  - PhenoAge (Levine 2018 coefficients; out of sample here, as it was trained on
#    NHANES III): primary 1999 to 2010 (CRP), sensitivity 2015 to 2018 (hsCRP / 10);
#    displacement recomputed without the eight PhenoAge markers
#  - KDM (Klemera and Doubal, trained on NHANES III by sex; BioAge implementation)
#  - correlations, variance explained, joint Cox models, Harrell's C and a design
#    based bootstrap of differences in C (500 replicates, seed b)
# BioAge at commit b1f9fc0 (2 April 2026): installed package, or kdm_calc.R and
# NHANES3.rda from that commit of github.com/dayoonkwon/BioAge placed in data/bioage/.
# Later versions (0.2.0, 0.2.1) changed the KDM code and give slightly different values.
# Output: output/results/clocks_blood.rds (summaries) ; output/derived/clocks_blood_participants.rds (participant level)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
if (requireNamespace("BioAge", quietly = TRUE)) { kdm_calc <- BioAge::kdm_calc; utils::data("NHANES3", package = "BioAge", envir = environment())
} else { source(P("data", "bioage", "kdm_calc.R")); load(P("data", "bioage", "NHANES3.rda")) }
AN <- load_der("analysis"); D <- AN$D; A <- load_der("mortality_data") %>% filter(age >= 20); CV <- load_der("covariates"); ALT <- load_der("alt_outcomes")
SHARED <- c("LBDSALSI","LBDSCRSI","LBDSGLSI","LBDLYMNO","LBXMCVSI","LBXRDW","LBXSAPSI","LBXWBCSI")
# displacement without the PhenoAge markers (same pipeline as 21_axis_checks.R)
d32 <- measures(D, as.matrix(D[, setdiff(CORE, SHARED)]))$disp
raw <- D %>% dplyr::select(SEQN, all_of(CORE))
P0 <- A %>% inner_join(data.frame(SEQN = D$SEQN, disp32 = d32), by = "SEQN") %>% inner_join(CV %>% dplyr::select(SEQN, LBXCRP, LBXHSCRP, LBXLYPCT, sbp), by = "SEQN") %>% inner_join(raw, by = "SEQN")
P0$crp <- ifelse(!is.na(P0$LBXCRP), P0$LBXCRP, P0$LBXHSCRP / 10)
des <- function(d) svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~wt, data = d)
hr <- function(m, v) { s <- summary(m)$conf.int; data.frame(term = v, est = s[v, 1], lo = s[v, 3], hi = s[v, 4]) }
cx <- function(f, d) suppressMessages(svycoxph(as.formula(paste("Surv(t0,t1,ev) ~", f, "+ anycd + bmic + smk + edu + strata(sex, cycle)")), design = des(d)))
cC <- function(d, f) coxph(as.formula(paste("Surv(t0,t1,ev) ~ anycd + bmic + smk + edu", f, "+ strata(sex,cycle)")), data = d)$concordance["concordance"]
place <- function(P, clk) { set.seed(4); bt <- replicate(1000, { i <- sample.int(nrow(P), replace = TRUE); cor(P[[clk]][i], P$disp[i]) - cor(P[[clk]][i], P$dys[i]) })
  r2 <- function(f) summary(lm(as.formula(f), P, weights = wt))$r.squared
  data.frame(r_disp = cor(P[[clk]], P$disp), r_disp32 = if ("disp32" %in% names(P)) cor(P[[clk]], P$disp32) else NA, r_dys = cor(P[[clk]], P$dys),
             diff = cor(P[[clk]], P$disp) - cor(P[[clk]], P$dys), diff_lo = quantile(bt, .025), diff_hi = quantile(bt, .975),
             R2_disp = r2(paste(clk, "~ disp")), R2_dys = r2(paste(clk, "~ dys")), R2_both = r2(paste(clk, "~ disp + dys"))) }
cboot <- function(P, clk, R = 500) { cs <- function(d) sapply(c("", paste0("+", clk), "+dys", paste0("+", clk, "+dys"), paste0("+", clk, "+dys+disp")), function(f) cC(d, f))
  cl <- split(seq_len(nrow(P)), P$psu); st <- tapply(names(cl), sub(" [^ ]+$", "", names(cl)), identity)
  cdir <- file.path(DIR$results, "chunks_cboot"); dir.create(cdir, showWarnings = FALSE)
  for (s0 in seq(1, R, by = 100)) { fn <- file.path(cdir, sprintf("%s_%04d.rds", clk, s0)); if (file.exists(fn)) next
    if (MAXC > 0 && NEWC >= MAXC) { msg("Chunk limit reached; rerun to continue"); quit(save = "no", status = 3) }; NEWC <<- NEWC + 1; msg("C bootstrap", clk, s0)
    saveRDS(t(sapply(s0:min(s0 + 99, R), function(b) { set.seed(b); ids <- unlist(lapply(st, function(u) sample(u, length(u), TRUE)), use.names = FALSE); cs(P[unlist(cl[ids], use.names = FALSE), ]) })), fn) }
  B <- do.call(rbind, lapply(list.files(cdir, paste0("^", clk, "_"), full.names = TRUE), readRDS))[seq_len(R), ]
  list(point = cs(P), boot = B) }
MAXC <- as.integer(Sys.getenv("PCLT_MAX_CHUNKS", unset = "0")); NEWC <- 0

msg("PhenoAge")
P0 <- P0 %>% filter(!is.na(crp), !is.na(LBXLYPCT)); P0$crp[P0$crp <= 0] <- min(P0$crp[P0$crp > 0]) / sqrt(2)
xb <- with(P0, -19.907 - 0.0336 * LBDSALSI + 0.0095 * LBDSCRSI + 0.1953 * LBDSGLSI + 0.0954 * log(crp) - 0.0120 * LBXLYPCT + 0.0268 * LBXMCVSI + 0.3306 * LBXRDW + 0.00188 * LBXSAPSI + 0.0554 * LBXWBCSI + 0.0804 * age)
k <- (exp(120 * 0.0076927) - 1) / 0.0076927; P0$pheno <- 141.50225 + (log(0.00553 * k) + xb) / 0.090165
pheno_run <- function(P) { P$paa <- resid(lm(pheno ~ age, P)); P$paa <- P$paa / sd(P$paa)
  list(n = nrow(P), deaths = sum(P$ev), place = place(P, "paa"),
       models = rbind(cbind(model = "alone", hr(cx("paa", P), "paa")), cbind(model = "with dys", hr(cx("paa + dys", P), c("paa", "dys"))),
                      cbind(model = "all three", hr(cx("paa + dys + disp", P), c("paa", "dys", "disp"))), cbind(model = "all three, displacement without PhenoAge markers", hr(cx("paa + dys + disp32", P), c("paa", "dys", "disp32"))),
                      cbind(model = "displacement without PhenoAge markers and dys", hr(cx("disp32 + dys", P), c("disp32", "dys")))), data = P) }
PH1 <- pheno_run(P0[!is.na(P0$LBXCRP), ]); PH2 <- pheno_run(P0[is.na(P0$LBXCRP), ])
msg("KDM")
K <- A %>% inner_join(CV %>% dplyr::select(SEQN, sbp), by = "SEQN") %>% inner_join(raw, by = "SEQN") %>% filter(is.finite(sbp)) %>%
  mutate(sampleID = SEQN, gender = ifelse(sex == "Male", 1, 2), totchol = LBDSCHSI * 38.67, hba1c = LBXGH, albumin = LBDSALSI / 10, creat = LBDSCRSI / 88.42, alp = LBXSAPSI, bun = LBDSBUSI * 2.801)
bm <- c("sbp", "totchol", "hba1c", "albumin", "creat", "alp", "bun")
kd <- bind_rows(lapply(1:2, function(g) { tr <- kdm_calc(NHANES3 %>% filter(age >= 30, age <= 75, pregnant == 0, gender == g), bm)
  kdm_calc(as.data.frame(K %>% filter(gender == g)), bm, fit = tr$fit, s_ba2 = tr$fit$s_ba2)$data[, c("sampleID", "kdm")] }))
K <- K %>% left_join(kd, by = "sampleID") %>% filter(is.finite(kdm)); K$kaa <- resid(lm(kdm ~ age, K)); K$kaa <- K$kaa / sd(K$kaa)
KD <- list(n = nrow(K), deaths = sum(K$ev), place = place(K, "kaa"),
           models = rbind(cbind(model = "alone", hr(cx("kaa", K), "kaa")), cbind(model = "with dys", hr(cx("kaa + dys", K), c("kaa", "dys"))), cbind(model = "all three", hr(cx("kaa + dys + disp", K), c("kaa", "dys", "disp")))))
msg("Design based bootstrap of C differences (500 replicates each)")
Cph <- cboot(PH1$data, "paa"); Ckd <- cboot(K, "kaa")
B <- inner_join(K[, c("SEQN", "kaa")], PH1$data[, c("SEQN", "paa")], by = "SEQN")
save_der(list(pheno_data = PH1$data[, c("SEQN", "paa")], kdm_data = K[, c("SEQN", "kaa")]), "clocks_blood_participants")   # participant level: derived only
save_res(list(pheno_primary = PH1[c("n", "deaths", "place", "models")], pheno_hscrp = PH2[c("n", "deaths", "place", "models")], kdm = KD,
              c_pheno = Cph, c_kdm = Ckd, r_kdm_pheno = cor(B$kaa, B$paa), cor_disp_disp32 = cor(D$disp, d32)), "clocks_blood")
msg("PhenoAge r(disp) ", round(PH1$place$r_disp, 2), "| KDM r(disp) ", round(KD$place$r_disp, 2))
