# =============================================================================
# 05_exposures.R
# Tier 2 (environmental chemicals) eligibility and values for the exposure screen.
# Candidates: laboratory analytes (LBX/URX) with an NHANES limit of detection flag
# in at least one cycle and at least 100 measured participants per cycle.
# Eligible: measured in at least two cycles in each half of the alternating split
# and detected in at least 50% within each half (detection computed where the
# flag exists). Exclusions: non environmental analytes, cotinine (Tier 1)
# and tap water trihalomethanes. Harmonisation: PFOA and PFOS from 2013 as the sum
# of linear and branched isomers (2013 to 2014 from the surplus serum file).
# Values below the limit of detection are those supplied by NCHS (LOD / sqrt 2).
# Output: output/derived/tier2_eligibility.rds, output/derived/tier2_long.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
idx <- load_der("header_index")
core_cols <- c(CORE, unlist(ALIAS))
cand <- sort(unique(idx$var[grepl("^(LBX|URX)", idx$var)]))
cand <- setdiff(cand, core_cols)
lcname <- function(v) substr(paste0(substr(v, 1, 2), "D", substr(v, 4, nchar(v)), "LC"), 1, 8)
has_lc <- cand[sapply(cand, function(v) any(idx$var == lcname(v)))]

msg("Screening", length(has_lc), "candidate analytes with detection flags")
inv <- do.call(rbind, lapply(has_lc, function(v) {
  x <- get_var(v, lc = TRUE); if (is.null(x)) return(NULL)
  x %>% group_by(cycle) %>% summarise(n = n(), det = if (all(is.na(below_lod))) NA_real_ else mean(below_lod == 0, na.rm = TRUE)) %>%
    filter(n >= 100) %>% mutate(var = v)
}))
inv$half <- ifelse(inv$cycle %in% HALF_A, "A", "B")
E <- inv %>% group_by(var) %>% summarise(
  nA_cyc = sum(half == "A"), nB_cyc = sum(half == "B"),
  detA = if (any(half == "A" & !is.na(det))) weighted.mean(det[half == "A" & !is.na(det)], n[half == "A" & !is.na(det)]) else NA_real_,
  detB = if (any(half == "B" & !is.na(det))) weighted.mean(det[half == "B" & !is.na(det)], n[half == "B" & !is.na(det)]) else NA_real_,
  cycles = paste(substr(sort(cycle), 3, 4), collapse = ","))
E$eligible <- E$nA_cyc >= 2 & E$nB_cyc >= 2 & coalesce(E$detA, E$detB) >= 0.5 & coalesce(E$detB, E$detA) >= 0.5
EXCL <- c(URXUCR = "urinary creatinine (covariate)", URXUMA = "urinary albumin", LBXSTB = "bilirubin", LBXIN = "insulin",
          LBXML1 = "fatty acid", LBXMR1 = "fatty acid", LBXVIA = "vitamin A", LBXGTC = "carotenoid", LBXCOT = "cotinine (Tier 1)",
          URXUIO = "iodine", URXDMA = "phytoestrogen", URXEQU = "phytoestrogen", URXETD = "phytoestrogen", URXETL = "phytoestrogen",
          URXGNS = "phytoestrogen", URXDAZ = "phytoestrogen", LBXWBF = "tap water", LBXWBM = "tap water", LBXWCF = "tap water", LBXWCM = "tap water")
E$excluded <- E$var %in% names(EXCL)
T2 <- E$var[E$eligible & !E$excluded]
invariant(sum(E$eligible) == 106 && length(T2) == 86, "106 eligible Tier 2 analytes, 86 environmental")
save_der(list(inventory = E, exclusions = EXCL, tier2 = T2), "tier2_eligibility")
msg("Candidates:", nrow(E), "| eligible:", sum(E$eligible), "| eligible environmental:", length(T2))

# values with their subsample weights
long <- do.call(rbind, lapply(T2, function(v) {
  x <- get_var(v, weight = TRUE); x <- x[, c("SEQN", "cycle", "value", "w")]
  if (v %in% c("LBXPFOA", "LBXPFOS")) {
    iso <- if (v == "LBXPFOA") c("LBXNFOA", "LBXBFOA") else c("LBXNFOS", "LBXMFOS")
    a <- get_var(iso[1], weight = TRUE); b <- get_var(iso[2]); a$value <- a$value + b$value[match(a$SEQN, b$SEQN)]
    ssf <- grep("SSPFAS_H", idx$path, ignore.case = TRUE, value = TRUE)
    if (!length(ssf)) stop("Missing NHANES 2013 to 2014 surplus serum PFAS file SSPFAS_H.xpt in data/nhanes/2013-2014/")
    ss <- as.data.frame(zap_labels(read_xpt(ssf[1])))
    s2 <- if (v == "LBXPFOA") ss$SSNPFOA + ss$SSBPFOA else ss$SSNPFOS + ss$SSMPFOS
    x <- rbind(x, a[!is.na(a$value), c("SEQN", "cycle", "value", "w")],
               data.frame(SEQN = ss$SEQN, cycle = "2013-2014", value = s2, w = ss$WTSSBH2Y)[!is.na(s2), ])
  }
  x$var <- v; x
}))
save_der(long, "tier2_long")
msg("Tier 2 values:", nrow(long), "rows for", length(unique(long$var)), "analytes")
