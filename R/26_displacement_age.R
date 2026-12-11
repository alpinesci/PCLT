# =============================================================================
# 26_displacement_age.R
# Runs after 20_mortality.R, which creates the mortality sample it uses.
# Secondary analysis: displacement at the age edges and
# sampling density by age.
#  - survey weighted mean displacement with 95% interval by sex and single year of age,
#    12 to 79 (analysis set; design within cycle, weights divided by the number of
#    cycles), and in the mortality sample (18 to 79, its own weights); every age with
#    an absolute mean above 0.1 SD is flagged (possible edge bias of the loess
#    reference, span 0.5)
#  - participants by sex and single year of age: analysis set, all examined
#    participants, and analysis set by cycle
# Output: output/results/displacement_age.rds (aggregated; no participant level rows)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
D <- load_der("analysis")$D; M <- load_der("mortality_data"); C40 <- load_der("core40")
by_age <- function(d, w, sample_lab) {
  d$ww <- w; ds <- svydesign(ids = ~psu, strata = ~strat, nest = TRUE, weights = ~ww, data = d)
  r <- svyby(~disp, ~sex + age, ds, svymean, na.rm = TRUE); se <- SE(r)
  out <- data.frame(sample = sample_lab, sex = r$sex, age = r$age, mean = r$disp, lo = r$disp - 1.96 * se, hi = r$disp + 1.96 * se,
                    n = as.vector(table(paste(d$sex, d$age))[paste(r$sex, r$age)]))
  out$flag <- abs(out$mean) > 0.1; out$edge <- out$age %in% c(12:14, 77:79); out[order(out$sex, out$age), ] }
DA <- D %>% mutate(psu = paste(cycle, SDMVSTRA, SDMVPSU), strat = paste(cycle, SDMVSTRA))
res_a <- by_age(DA, DA$WTMEC2YR / length(unique(DA$cycle)), "Analysis set, 12 to 79")
res_m <- by_age(M, M$wt, "Mortality sample, 18 to 79")
invariant(isTRUE(all.equal(weighted.mean(DA$disp, DA$WTMEC2YR), 0, tolerance = 0.05)), "displacement is centred overall")
counts <- list(analysis = as.data.frame.matrix(table(D$age, D$sex)), examined = as.data.frame.matrix(table(C40$RIDAGEYR[C40$RIDAGEYR >= 12 & C40$RIDAGEYR <= 79], C40$RIAGENDR[C40$RIDAGEYR >= 12 & C40$RIDAGEYR <= 79])),
               analysis_by_cycle = as.data.frame.matrix(table(D$age, D$cycle)))
names(counts$examined) <- c("Male", "Female")
save_res(list(analysis = res_a, mortality = res_m, counts = counts), "displacement_age")
fl <- rbind(res_a[res_a$flag, ], res_m[res_m$flag, ])
msg("Ages with |mean displacement| above 0.1 SD:", nrow(fl), "|", paste(sprintf("%s %s %d: %.2f", substr(fl$sample, 1, 4), fl$sex, fl$age, fl$mean), collapse = "; "))
