# =============================================================================
# 16_fig4b_density.R
# Binned summary of displacement and dysregulation for Figure 4b, so that the figure is
# drawn from output/results alone: hexagonal bin counts (55 bins), the two dimensional
# density contours (6 levels) and the least squares line, each computed with the same
# ggplot2 statistics as the original figure, over the central 99% of both measures.
# Output: output/results/fig4b_density.rds (aggregated; no participant level rows)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
library(ggplot2); library(hexbin)
AD <- load_der("analysis")$D
qx <- quantile(AD$disp, c(.005, .995)); qy <- quantile(AD$dys, c(.005, .995)); W <- AD[AD$disp >= qx[1] & AD$disp <= qx[2] & AD$dys >= qy[1] & AD$dys <= qy[2], c("disp", "dys")]
g <- ggplot(W, aes(disp, dys)) + geom_hex(bins = 55) + geom_density_2d(bins = 6) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE)
b <- ggplot_build(g)
hex <- b$data[[1]][, c("x", "y", "count", "width", "height")]; con <- b$data[[2]][, c("x", "y", "group", "piece", "level")]; lin <- b$data[[3]][, c("x", "y")]
invariant(min(hex$count) >= 1, "hexagon counts are aggregates")
save_res(list(hex = hex, contours = con, line = lin, n = nrow(W), limits = list(disp = qx, dys = qy)), "fig4b_density")
msg("Figure 4b summary saved:", nrow(hex), "hexagons;", length(unique(con$group)), "contour paths")
