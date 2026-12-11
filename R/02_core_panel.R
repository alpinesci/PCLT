# =============================================================================
# 02_core_panel.R
# Builds the pooled analysis dataset: examined participants aged 12 to 79 in the
# ten cycles, demographics and design variables, and the 40 core analytes.
# Harmonisation: variable name aliases in 2001 to 2002 (alkaline phosphatase,
# LDH) and HDL (precipitation method 1999 to 2002, direct method from 2003);
# NCHS correction of 1999 to 2000 serum creatinine (standard creatinine =
# 1.013 x original + 0.147, mg/dL; no correction needed for 2001 to 2004).
# Output: output/derived/core40.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))

msg("Demographics")
demo <- do.call(rbind, lapply(CYCLES, function(cy) {
  d <- read_nh(cy, "DEMO")
  keep <- intersect(c("SEQN","RIDSTATR","RIAGENDR","RIDAGEYR","RIDRETH1","DMDEDUC2","INDFMPIR","RIDEXPRG",
                      "SDMVPSU","SDMVSTRA","WTMEC2YR","WTINT2YR"), names(d))
  d <- d[, keep]; d$cycle <- cy; d
}))
D <- demo %>% filter(RIDSTATR == 2, RIDAGEYR >= 12, RIDAGEYR <= 79)

msg("Core analytes")
for (v in CORE) {
  x <- do.call(rbind, lapply(c(v, ALIAS[[v]]), function(nm) { r <- get_var(nm); if (!is.null(r)) r$name <- nm; r }))
  x <- x %>% arrange(desc(name == v)) %>% distinct(SEQN, .keep_all = TRUE)   # one value per participant
  D[[v]] <- x$value[match(D$SEQN, x$SEQN)]
}
# NCHS recalibration of 1999 to 2000 serum creatinine (SI units: umol/L = mg/dL x 88.4)
i <- D$cycle == "1999-2000" & !is.na(D$LBDSCRSI)
D$LBDSCRSI[i] <- (1.013 * D$LBDSCRSI[i] / 88.4 + 0.147) * 88.4

D <- D %>% mutate(sex = ifelse(RIAGENDR == 1, "Male", "Female"), age = RIDAGEYR,
                  strat = paste(cycle, SDMVSTRA), psu = paste(cycle, SDMVSTRA, SDMVPSU))
invariant(nrow(D) == 65433, "65,433 examined participants aged 12 to 79")
invariant(sum(complete.cases(D[, CORE]) & D$WTMEC2YR > 0) == 59866, "59,866 participants complete on the core panel")
invariant(all(sort(unique(D$cycle)) == CYCLES), "ten cycles present")
save_der(D, "core40")
msg("Examined participants aged 12 to 79:", nrow(D), "| complete on the 40 analytes:", sum(complete.cases(D[, CORE]) & D$WTMEC2YR > 0))
