# =============================================================================
# run_all.R  Single entry point: rebuilds every derived dataset, result object,
# figure and table from the raw data files described in README.md.
# Usage (from the repository root):  Rscript run_all.R
# Optional: PCLT_NBOOT=100 Rscript run_all.R   (fewer bootstrap replicates, quick test)
# =============================================================================
Sys.setenv(PCLT_ROOT = normalizePath(getwd()))
modules <- sort(list.files("R", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE))
modules <- setdiff(modules, "R/00_setup.R")
for (m in modules) { cat("\n====", m, "====\n"); t0 <- Sys.time(); source(m, local = new.env()); cat("  done in", format(round(Sys.time() - t0, 1)), "\n") }
writeLines(capture.output(sessionInfo()), file.path("output", "session_info.txt"))
