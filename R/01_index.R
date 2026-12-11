# =============================================================================
# 01_index.R
# Builds an index of every NHANES .xpt file (cycle, file, column names) by
# reading file headers only. Later modules use get_var() to extract a variable
# from whichever file of a cycle contains it, without hard coding file names
# (NHANES renamed several laboratory files between cycles).
# Output: output/derived/header_index.rds
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))

msg("Indexing NHANES file headers")
idx <- do.call(rbind, lapply(CYCLES, function(cy) {
  fs <- nh_files(cy)
  if (!length(fs)) stop("No .xpt files found for cycle ", cy, " in ", file.path(DIR$nhanes, cy))
  do.call(rbind, lapply(fs, function(f) {
    nm <- tryCatch(names(read_xpt(f, n_max = 0)), error = function(e) character(0))
    if (!length(nm)) return(NULL)
    data.frame(cycle = cy, file = basename(f), path = f, var = nm, stringsAsFactors = FALSE)
  }))
}))
save_der(idx, "header_index")
msg("Indexed", length(unique(paste(idx$cycle, idx$file))), "files")
