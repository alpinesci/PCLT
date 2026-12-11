# =============================================================================
# 94_supplementary.R
# Supplementary Information figures, drawn only from saved result objects.
#  S1 assay comparability: standardised cycle steps of the 40 core biomarkers
#  S2 rate of change robustness: median (primary), root mean square,
#     unweighted; split half rates by stage
#  S3 54 biomarker panel, 2013 to 2016: trajectory, male and female distance with
#     the BIC selected breakpoints
#  S4 54 biomarker panel: drivers at the original boundaries, including sex hormones
#  S5 54 biomarker panel: menopause analyses A1 to A3
#  S7 decomposition of the menopausal sex axis shift into biomarkers and mechanism groups
#  S8 secondary analysis, robustness: boundaries in subsamples with equal n per age, BIC under shuffled age, mean displacement by age
#  S6 population level subsets (not obese, never smokers, not depressed; displacement
#     versus size matched nulls, SD; open symbols: SD only under the Age Gap rule)
# Output: output/figures/S1 to S8 (.pdf, .png)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
source(P("R", "fig_theme.R"))
TS <- 6 / .pt; FIG <- function(n) file.path(DIR$figures, n)
lv <- function(d) { d$lab <- factor(d$lab, levels = rev(unique(d$lab))); d }
fp <- function(d, xlab, null = 1, logx = TRUE, digits = 2) { d$shp <- sigshape(d$lo, d$hi, null, digits)
  g <- ggplot(d, aes(est, lab)) + geom_vline(xintercept = null, linewidth = 0.3, colour = "grey20") + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35) +
    geom_point(aes(shape = I(shp)), size = 1.5, fill = "white", stroke = 0.5) + labs(x = xlab, y = NULL) + theme_pclt(); if (logx) g <- g + scale_x_log10(); g }

######## S1 assay comparability
E0 <- load_res("e0_assay"); st <- as.data.frame(E0$steps); st$bm <- CORE_NAMES[rownames(st)]
sl <- tidyr::pivot_longer(st, -bm, names_to = "boundary", values_to = "step"); ord <- sl %>% group_by(bm) %>% summarise(m = max(abs(step))) %>% arrange(m)
sl$bm <- factor(sl$bm, levels = ord$bm); cyl <- setNames(paste0(substr(CYCLES[-10], 1, 4), "\u2013", substr(CYCLES[-10], 8, 9), " to ", substr(CYCLES[-1], 1, 4), "\u2013", substr(CYCLES[-1], 8, 9)), colnames(E0$steps))
sl$boundary <- factor(cyl[sl$boundary], levels = cyl)
s1 <- ggplot(sl, aes(boundary, bm, fill = pmax(pmin(step, 1), -1))) + geom_tile(colour = "white", linewidth = 0.3) + geom_point(data = sl[abs(sl$step) > 0.2, ], size = 0.5) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), name = "Step\n(SD)") + labs(x = "Between adjacent cycles", y = NULL) + theme_pclt() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_a4(s1, FIG("S1"), content_h = 150)

######## S2 rate robustness
RT <- load_res("rates"); lab <- RT$median_ratios$ratio
rr <- rbind(data.frame(lab = lab, version = "Median (primary)", est = RT$median_ratios$est, lo = RT$median_ratios$lo, hi = RT$median_ratios$hi),
            data.frame(lab = lab, version = "Root mean square", est = RT$rms_ratios$est, lo = RT$rms_ratios$lo, hi = RT$rms_ratios$hi),
            data.frame(lab = lab, version = "Unweighted, median", est = RT$unweighted_median, lo = NA, hi = NA))
rr$lab <- factor(sub(": ", ":\n", sub(" vs ", "\nvs ", rr$lab)), levels = rev(unique(sub(": ", ":\n", sub(" vs ", "\nvs ", lab)))))
a <- ggplot(rr, aes(est, lab, colour = version, shape = version)) + geom_vline(xintercept = 1, linewidth = 0.3) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35, position = position_dodge(.6), na.rm = TRUE) +
  geom_point(size = 1.5, position = position_dodge(.6)) + scale_x_log10(breaks = c(0.5, 1, 2, 4, 8)) + scale_colour_manual(values = c("black", "grey55", "#E69F00"), name = NULL) + scale_shape_manual(values = c(16, 17, 1), name = NULL) +
  labs(x = "Ratio of rates (log scale)", y = NULL) + theme_pclt() + theme(legend.position = "top")
sh <- as.data.frame(RT$split_half); sh$stage <- factor(sh$stage, levels = STAGES)
b <- ggplot(sh, aes(stage, rate, colour = sex)) + geom_point(size = 1.8, position = position_dodge(.4), na.rm = TRUE) + scale_colour_manual(values = COL_SEX, name = NULL) +
  scale_x_discrete(labels = c("Early\nAdolescence", "Sexual\nDivergence", "Sexual\nConvergence", "Late\nAdulthood")) + labs(x = NULL, y = "Unbiased split half rate\n(not estimable where missing)") + theme_pclt() + theme(legend.position = "top")
save_a4((a | b) + plot_layout(widths = c(1.3, 1)) + plot_annotation(tag_levels = "a"), FIG("S2"), content_h = 100)

######## S3 to S5 54 biomarker panel
P54 <- load_res("panel54"); C0 <- P54$C0
a <- ggplot(C0, aes(PC1, PC2, colour = sex)) + geom_path(linewidth = 0.4) + geom_point(size = 0.7) + scale_colour_manual(values = COL_SEX, name = NULL) +
  labs(x = sprintf("PC1 (%.0f%%)", 100 * P54$pv[1]), y = sprintf("PC2 (%.0f%%)", 100 * P54$pv[2])) + theme_pclt() + theme(legend.position = c(.85, .12))
b <- ggplot(P54$dist, aes(age, dist)) + geom_vline(xintercept = P54$psi_k0, linetype = 2, linewidth = 0.3) + geom_point(size = 0.9) + geom_line(aes(y = fit), linewidth = 0.6) +
  labs(x = "Age (years)", y = "Male\u2013female distance (54 biomarkers)") + theme_pclt()
save_a4((a | b) + plot_annotation(tag_levels = "a"), FIG("S3"), content_h = 80)
DR <- P54$drivers; sel <- unique(unlist(lapply(rownames(DR$obs), function(r) { o <- DR$obs[r, ]; sig <- DR$lo[r, ] > 0 | DR$hi[r, ] < 0; kk <- order(-abs(o)); names(o)[kk[sig[kk]][1:5]] }))); sel <- sel[!is.na(sel)]
H <- do.call(rbind, lapply(rownames(DR$obs), function(r) data.frame(col = r, v = sel, est = DR$obs[r, sel], sig = (DR$lo[r, sel] > 0 | DR$hi[r, sel] < 0))))
H$sex <- ifelse(grepl("Female", H$col), "Female", "Male"); H$b <- factor(paste0("~", sub(".* ", "", H$col), " y"), levels = paste0("~", c(17, 43, 55, 68), " y"))
H$name <- DR$names[H$v]; ordv <- H %>% group_by(name) %>% summarise(m = max(abs(est))) %>% arrange(m); H$name <- factor(H$name, levels = ordv$name)
s4 <- ggplot(H, aes(b, name, fill = pmax(pmin(est, 1), -1))) + geom_tile(colour = "white", linewidth = 0.3) + geom_point(data = H[H$sig, ], size = 0.6) + facet_wrap(~sex) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), name = "Change\n(SD)") + labs(x = "Boundary (2013\u20132016 analysis)", y = NULL) + theme_pclt()
save_a4(s4, FIG("S4"), content_h = 150)
MN <- P54$menopause; g <- P54$gap
a1 <- MN$A1 %>% filter(outcome == "toMale") %>% mutate(lab = sub("status", "", term), est = 100 * est / g, lo = 100 * lo / g, hi = 100 * hi / g)
a3 <- MN$A3 %>% mutate(lab = c(statusHysterectomy = "Hysterectomy versus natural menopause", ooTRUE = "Both ovaries removed versus not", mhtTRUE = "Ever hormone therapy versus never")[term], est = 100 * est / g, lo = 100 * lo / g, hi = 100 * hi / g)
a2 <- data.frame(lab = sprintf("Per 5 years since natural menopause (%d)\u2020", MN$A2$n), est = 100 * MN$A2$per5[1] / g, lo = 100 * MN$A2$per5[2] / g, hi = 100 * MN$A2$per5[3] / g)   # \u2020 drawn open: the primary spline test was not met (p 0.051)
d5 <- lv(rbind(a1[, c("lab", "est", "lo", "hi")], a2, a3[, c("lab", "est", "lo", "hi")])); d5$shp <- sigshape(d5$lo, d5$hi, 0); d5$shp[grepl("since natural menopause", d5$lab)] <- 21
s5 <- ggplot(d5, aes(est, lab)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey20") + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35, colour = ifelse(grepl("since natural", d5$lab), "grey55", "black")) +
  geom_point(aes(shape = I(shp)), size = 1.5, fill = "white", stroke = 0.5) + labs(x = "Sex axis position, % of the young adult sex gap (positive = toward males), 2013\u20132016", y = NULL) + theme_pclt()
save_a4(s5, FIG("S5"), content_h = 70)

######## S6 population level subsets
CH <- load_res("chronic"); L5 <- c("12-29", "30-44", "45-54", "55-64", "65-79")
sub6 <- c(not_obese = "Not obese", never_smokers = "Never smokers", not_depressed_phq5 = "Not depressed (PHQ-9 below 5)", not_depressed_phq10 = "Not depressed (PHQ-9 below 10)")
S6 <- do.call(rbind, lapply(names(sub6), function(k) { R <- CH$results[[k]]; do.call(rbind, lapply(c("Female", "Male"), function(s) do.call(rbind, lapply(L5, function(b) {
  kd <- paste(s, "disp", b); kp <- paste(s, "plane", b); ka <- paste(s, "axis", b); if (!kd %in% names(R$est) || is.na(R$est[[kd]])) return(NULL)
  dif <- R$rep[, kp] - R$rep[, ka]; ci <- quantile(dif, c(.025, .975), na.rm = TRUE)
  data.frame(subset = sub6[[k]], sex = s, band = b, est = R$est[[kd]], lo = quantile(R$rep[, kd], .025, na.rm = TRUE), hi = quantile(R$rep[, kd], .975, na.rm = TRUE),
             pass = ci[1] <= 0 & ci[2] >= 0 & CH$slope[b, s] >= 0.05) })))) }))
s6 <- ggplot(S6, aes(band, est, colour = sex, shape = pass)) + geom_hline(yintercept = 0, linewidth = 0.3) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.35, position = position_dodge(.5)) +
  geom_point(size = 1.6, fill = "white", stroke = 0.6, position = position_dodge(.5)) + facet_wrap(~subset, ncol = 2) + scale_colour_manual(values = COL_SEX, name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), labels = c(`TRUE` = "Years reportable", `FALSE` = "SD only (Age Gap rule)"), name = NULL) +
  labs(x = "Age band (years)", y = "Displacement versus size matched nulls (SD)") + theme_pclt() + theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1))
save_a4(s6, FIG("S6"), content_h = 150)
######## S7 decomposition of the menopausal sex axis shift (secondary analysis)
MD <- load_res("meno_decomposition"); GL <- c("Red cells and iron", "Lipids", "Urate and kidney", "Liver enzymes", "Other")
set7 <- list(c("core", "statusnatural", "NHANES, core panel: natural"), c("core", "statushysterectomy", "NHANES, core panel: hysterectomy"),
  c("shared_nhanes", "statusNatural", "NHANES, 12 shared: natural"), c("shared_nhanes", "statusHysterectomy", "NHANES, 12 shared: hysterectomy"),
  c("shared_knhanes", "statusNatural", "KNHANES, 12 shared: natural"), c("shared_knhanes", "statusSurgical", "KNHANES, 12 shared: surgical"))
G7 <- do.call(rbind, lapply(set7, function(z) cbind(setting = z[3], MD[[z[1]]][[z[2]]]$group))); G7$setting <- factor(G7$setting, levels = rev(sapply(set7, `[`, 3))); G7$group <- factor(G7$group, levels = rev(GL))
a <- ggplot(G7, aes(share, setting, fill = group)) + geom_col(width = 0.7) + geom_vline(xintercept = c(0, 100), linewidth = 0.3) +
  scale_fill_manual(values = c(`Red cells and iron` = "#B2182B", Lipids = "#E69F00", `Urate and kidney` = "#56B4E9", `Liver enzymes` = "#009E73", Other = "grey75"), breaks = GL, name = NULL) +
  labs(x = "Share of the menopausal shift toward the male trajectory (%)", y = NULL) + theme_pclt() + theme(legend.position = "top")
b7 <- MD$core$statusnatural$biomarker; b7 <- b7[order(b7$contribution), ]; b7$name <- factor(b7$name, levels = b7$name); b7$group <- factor(b7$group, levels = GL)
b <- ggplot(b7, aes(contribution, name, colour = group)) + geom_vline(xintercept = 0, linewidth = 0.3) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35) + geom_point(size = 1.3) +
  scale_colour_manual(values = c(`Red cells and iron` = "#B2182B", Lipids = "#E69F00", `Urate and kidney` = "#56B4E9", `Liver enzymes` = "#009E73", Other = "grey45"), name = NULL) +
  labs(x = "Contribution to the shift after natural menopause (PC1 units; total 2.61)", y = NULL) + theme_pclt() + theme(legend.position = "none")
save_a4(a / b + plot_layout(heights = c(0.55, 1.45)) + plot_annotation(tag_levels = "a"), FIG("S7"), content_h = 210)
######## S8 secondary analysis: robustness of the boundaries and displacement at the age edges
UN <- load_res("uniform_null"); BD <- load_res("boundaries"); DA <- load_res("displacement_age")
prim <- apply(BD$participant[, grep("^b3", colnames(BD$participant))], 2, quantile, c(.025, .5, .975), na.rm = TRUE)
rows8 <- c(sprintf("Primary, participant bootstrap\n(three selected in %.0f%%)", 100 * mean(BD$participant[, "kbest"] == 3, na.rm = TRUE)),
           sprintf("Equal n per age, weighted\n(three selected in %.0f%%)", 100 * UN$uniform_weighted$share3),
           sprintf("Equal n per age, unweighted\n(three selected in %.0f%%)", 100 * UN$uniform_unweighted$share3))
sm8 <- do.call(rbind, lapply(1:3, function(r) { s <- list(prim, UN$uniform_weighted$b3_summary, UN$uniform_unweighted$b3_summary)[[r]]
  data.frame(row = rows8[r], k = paste("Boundary", 1:3), lo = s[1, ], med = s[2, ], hi = s[3, ]) }))
pts8 <- rbind(data.frame(row = rows8[2], age = as.vector(UN$uniform_weighted$b3)), data.frame(row = rows8[3], age = as.vector(UN$uniform_unweighted$b3)))
sm8$row <- factor(sm8$row, levels = rev(rows8)); pts8$row <- factor(pts8$row, levels = rev(rows8))
a <- ggplot(sm8, aes(y = row)) + geom_vline(xintercept = BD$full[grep("^b3", names(BD$full))], linetype = 2, linewidth = 0.3, colour = "grey40") +
  geom_point(data = pts8, aes(x = age), colour = "grey70", size = 0.5, alpha = 0.5, position = position_jitter(height = 0.18, width = 0, seed = 1), na.rm = TRUE) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, group = k), height = 0, linewidth = 0.5) + geom_point(aes(x = med, group = k), size = 1.8) +
  scale_x_continuous(breaks = seq(10, 80, 10), limits = c(10, 80)) + labs(x = "Boundary age (years)\ndashed: primary estimates; bars: 2.5 to 97.5 percentiles", y = NULL,
  title = sprintf("200 subsamples with %d participants\nin every sex and single year of age cell", UN$n_min)) + theme_pclt() + theme(plot.title = element_text(size = 6.5))
kt <- rbind(data.frame(k = names(UN$null$table_k), n = as.vector(UN$null$table_k), rule = "BIC over 1 to 7 breakpoints (as in the pipeline)"),
            data.frame(k = names(UN$null$table_k0), n = as.vector(UN$null$table_k0), rule = "Straight line (0) included"))
kt$k <- factor(kt$k, levels = 0:7); kt$rule <- factor(kt$rule, levels = unique(kt$rule))
b <- ggplot(kt, aes(k, n, fill = rule)) + geom_col(position = position_dodge(0.8, preserve = "single"), width = 0.75) +
  scale_fill_manual(values = c("grey35", "grey75"), name = NULL) + scale_x_discrete(drop = FALSE) +
  labs(x = "Breakpoints selected by BIC", y = "Permutations (of 200)", title = sprintf("Age shuffled within sex and cycle (200 permutations)\nobserved data: three; lag 1 autocorrelation of the distance\nacross ages: null %.2f, observed %.2f", median(UN$null$dist_ac1), UN$full$dist_ac1)) +
  theme_pclt() + theme(legend.position = "top", legend.direction = "vertical", plot.title = element_text(size = 6.5))
c8 <- DA$analysis; c8$sex <- factor(c8$sex, levels = c("Female", "Male"))
c <- ggplot(c8, aes(age, mean, colour = sex)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.1, ymax = 0.1, fill = "grey93") + geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.3, alpha = 0.6, position = position_dodge(0.5)) + geom_point(size = 0.8, position = position_dodge(0.5)) +
  scale_colour_manual(values = COL_SEX, name = NULL) + scale_x_continuous(breaks = seq(10, 80, 10)) +
  labs(x = "Age (years)", y = "Mean displacement (SD), 95% interval", title = "Mean displacement by single year of age (shaded: within 0.1 SD)") + theme_pclt() + theme(legend.position = "top", plot.title = element_text(size = 6.5))
save_a4((a | b) / c + plot_layout(heights = c(1, 0.9), widths = c(1.4, 1)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 8, face = "bold", family = FONT)), FIG("S8"), content_h = 170)
msg("Supplementary figures saved")
