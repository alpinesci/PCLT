# =============================================================================
# 92_extended_data.R
# Extended Data Figures 1 to 10, drawn only from saved result objects. Published
# reference values in ED8c (NHANES 1999 to 2002 per 5 year hazard ratios) are
# literature constants, cited in the legend.
# Output: output/figures/ED1 to ED10 (.pdf, .png)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
source(P("R", "fig_theme.R"))
TS <- 6 / .pt; FIG <- function(n) file.path(DIR$figures, n)
lv <- function(d) { d$lab <- factor(d$lab, levels = rev(unique(d$lab))); d }
fp <- function(d, xlab, null = 1, logx = TRUE, digits = 2) { d$shp <- sigshape(d$lo, d$hi, null, digits)
  g <- ggplot(d, aes(est, lab)) + geom_vline(xintercept = null, linewidth = 0.3, colour = "grey20") + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35) +
    geom_point(aes(shape = I(shp)), size = 1.5, fill = "white", stroke = 0.5) + labs(x = xlab, y = NULL) + theme_pclt(); if (logx) g <- g + scale_x_log10(); g }
CC <- c(Displacement = "#009E73", Dysregulation = "#CC79A7")
fp2 <- function(d, xlab, null = 1, logx = TRUE, cols = CC) { d$shp <- sigshape(d$lo, d$hi, null)
  g <- ggplot(d, aes(est, lab, colour = comp)) + geom_vline(xintercept = null, linewidth = 0.3) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35, position = position_dodge(.55)) +
    geom_point(aes(shape = I(shp)), size = 1.5, fill = "white", stroke = 0.5, position = position_dodge(.55)) + scale_colour_manual(values = cols, name = NULL) + labs(x = xlab, y = NULL) +
    theme_pclt() + theme(legend.position = "top"); if (logx) g <- g + scale_x_log10(); g }
E1 <- load_res("e1")

######## ED1 PCA structure
ve <- E1$p$sdev^2 / sum(E1$p$sdev^2)
a <- ggplot(data.frame(k = 1:10, v = 100 * ve[1:10]), aes(k, v)) + geom_col(fill = "grey50", width = 0.7) + scale_x_continuous(breaks = 1:10) + labs(x = "Principal component", y = "Variance explained (%)") + theme_pclt()
vd <- data.frame(pc = rep(c("PC1 (sex axis)", "PC2 (ageing axis)"), each = 3), src = rep(c("Sex", "Age", "Age by sex"), 2), v = c(E1$decomp["PC1", c("sex", "age", "interaction")], E1$decomp["PC2", c("sex", "age", "interaction")]))
b <- ggplot(vd, aes(pc, v, fill = src)) + geom_col(width = 0.6) + scale_fill_manual(values = c(Age = "grey30", Sex = "grey65", "Age by sex" = "grey88"), name = NULL) + labs(x = NULL, y = "Variance of the component (%)") + theme_pclt() + theme(legend.position = "right")
L <- data.frame(bm = CORE_NAMES[rownames(E1$p$rotation)], PC1 = E1$p$rotation[, 1], PC2 = E1$p$rotation[, 2])
lp <- function(k) { d <- L[order(L[[k]]), ]; d$bm <- factor(d$bm, levels = d$bm); ggplot(d, aes(.data[[k]], bm)) + geom_col(fill = ifelse(d[[k]] > 0, "#B2182B", "#2166AC"), width = 0.7) + labs(x = paste(k, "loading"), y = NULL) + theme_pclt() }
save_a4((a | b) / (lp("PC1") | lp("PC2")) + plot_layout(heights = c(0.6, 1.4)) + plot_annotation(tag_levels = "a"), FIG("ED1"), content_h = 230)

######## ED2 core panel validity and single cycle agreement
V <- load_res("e0_assay")$validity
v2 <- data.frame(lab = c("Procrustes r, females", "Procrustes r, males", "PC1 correlation", "PC2 correlation"), est = c(V$procrustes, V$cor_pc))
a <- ggplot(v2, aes(est, factor(lab, levels = rev(lab)))) + geom_point(size = 1.8) + scale_x_continuous(limits = c(0.9, 1)) + labs(x = "Agreement of the 40 biomarker core panel with\nthe 54 biomarker panel (2013\u20132016)", y = NULL) + theme_pclt()
bb <- data.frame(panel = rep(c("54 biomarker panel", "40 biomarker core panel"), each = 3), b = rep(c("First", "Second", "Third"), 2), age = c(V$boundaries["panel54", ], V$boundaries["core40", ]))
b <- ggplot(bb, aes(age, b, shape = panel)) + geom_point(size = 1.8, fill = "white") + scale_shape_manual(values = c(16, 21), name = NULL) + labs(x = "Boundary age, 2013\u20132016 (years)", y = NULL) + theme_pclt() + theme(legend.position = "top")
ca <- E1$cyc_agree[, c("cycle", "sex", "r")]
c <- ggplot(ca, aes(cycle, r, colour = sex, shape = sex)) + geom_point(size = 1.6, position = position_dodge(.45)) + scale_colour_manual(values = COL_SEX, name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  scale_y_continuous(limits = c(0.85, 1)) + labs(x = "Survey cycle", y = "Procrustes r with the\npooled trajectory") + theme_pclt() + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
save_a4((a | b | c) + plot_layout(widths = c(1, 0.9, 1.3)) + plot_annotation(tag_levels = "a"), FIG("ED2"), content_h = 75)

######## ED3 KNHANES details
KC <- load_res("knhanes_compare"); LL <- KC$loadings
LL2 <- rbind(data.frame(bm = LL$biomarker, pc = "PC1 (sex axis)", NHANES = LL$NHANES_PC1, KNHANES = LL$KNHANES_PC1), data.frame(bm = LL$biomarker, pc = "PC2 (ageing axis)", NHANES = LL$NHANES_PC2, KNHANES = LL$KNHANES_PC2))
a <- ggplot(LL2, aes(NHANES, KNHANES)) + geom_abline(linetype = 2, linewidth = 0.3) + geom_hline(yintercept = 0, linewidth = 0.2) + geom_vline(xintercept = 0, linewidth = 0.2) + geom_point(size = 1.3) +
  ggrepel::geom_text_repel(aes(label = bm), size = TS, seed = 1, min.segment.length = 0, max.overlaps = Inf, box.padding = 0.35, point.padding = 0.15, force = 3, max.iter = 50000, max.time = 10, segment.size = 0.25, segment.colour = "grey40") + facet_wrap(~pc) + labs(x = "NHANES loading", y = "KNHANES loading") + theme_pclt()
sp <- KC$primary$spearman; sp2 <- data.frame(sex = rep(c("Females", "Males"), each = 2), axis = rep(c("PC1", "PC2"), 2), v = c(sp[, "F"], sp[, "M"]))
b <- ggplot(sp2, aes(axis, v, colour = sex)) + geom_point(size = 2, position = position_dodge(.4)) + scale_colour_manual(values = c(Females = unname(COL_SEX["Female"]), Males = unname(COL_SEX["Male"])), name = NULL) +
  scale_y_continuous(limits = c(0.75, 1)) + labs(x = NULL, y = "Spearman correlation across ages\n(NHANES versus KNHANES)") + theme_pclt() + theme(legend.position = "top")
bk <- rbind(data.frame(src = "NHANES (pooled)", age = KC$primary$boundaries_nhanes$bic_fit), data.frame(src = "KNHANES", age = KC$primary$boundaries_knhanes$bic_fit),
            data.frame(src = "KNHANES, standardised\nwithin year", age = KC$within_year$boundaries_knhanes$bic_fit))   # boundaries selected by BIC
c <- ggplot(bk, aes(age, src, shape = src)) + geom_point(size = 1.8) + scale_shape_manual(values = c(1, 2, 16), guide = "none") + labs(x = "Boundaries selected by BIC,\n12 shared biomarkers (years)", y = NULL) + theme_pclt()
save_a4(a / (b | c) + plot_layout(heights = c(1.4, 0.8)) + plot_annotation(tag_levels = "a"), FIG("ED3"), content_h = 180)

######## ED4 boundaries
BN <- load_res("boundaries")
a <- ggplot(data.frame(k = 1:7, bic = E1$bic), aes(k, bic)) + geom_line(linewidth = 0.4) + geom_point(size = 1.6, shape = ifelse(1:7 == which.min(E1$bic), 16, 21), fill = "white") + scale_x_continuous(breaks = 1:7) +
  labs(x = "Number of boundaries", y = "BIC") + theme_pclt()
fq <- rbind(data.frame(src = "Participant bootstrap", k = BN$participant[, "kbest"]), data.frame(src = "Design based bootstrap", k = BN$design[, "kbest"])) %>% count(src, k) %>% group_by(src) %>% mutate(p = 100 * n / sum(n))
b <- ggplot(fq, aes(factor(k), p, fill = src)) + geom_col(position = position_dodge(.75), width = 0.7) + scale_fill_manual(values = c("grey70", "grey30"), name = NULL) + labs(x = "Number of boundaries selected by BIC", y = "Replicates (%)") + theme_pclt() + theme(legend.position = "top")
bl <- rbind(data.frame(src = "Participant", BN$participant[, grep("^b3", colnames(BN$participant))]), data.frame(src = "Design based", BN$design[, grep("^b3", colnames(BN$design))]))
names(bl)[2:4] <- c("First", "Second", "Third"); bl <- tidyr::pivot_longer(bl, -src)
c <- ggplot(bl, aes(value, fill = src)) + geom_density(alpha = 0.5, colour = NA) + facet_wrap(~name, scales = "free") + scale_fill_manual(values = c("grey30", "grey70"), name = NULL) + labs(x = "Boundary age (years)", y = "Density") + theme_pclt() + theme(legend.position = "top")
save_a4((a | b) / c + plot_annotation(tag_levels = "a"), FIG("ED4"), content_h = 150)

######## ED5 menopause details (years since menopause stated in the legend)
MN <- load_res("menopause"); e <- MN$e2c
rc <- e %>% filter(outcome %in% c("disp", "disp_nored")) %>% mutate(lab = ifelse(term == "stnatural", "Natural menopause", "Hysterectomy"), comp = ifelse(outcome == "disp", "All 40 biomarkers", "Without red\ncell indices"))
a <- fp2(lv(rc), "Displacement versus menstruating\nfemales aged 40 to 60 (SD)", null = 0, logx = FALSE, cols = c("All 40 biomarkers" = "black", "Without red\ncell indices" = "grey60"))
rb <- e %>% filter(outcome %in% c("LBXRDW", "LBXMC", "LBXHGB")) %>% mutate(lab = paste0(c(LBXRDW = "RDW (%)", LBXMC = "MCHC (g/dL)", LBXHGB = "Haemoglobin (g/dL)")[outcome], ",\n", ifelse(term == "stnatural", "natural", "hysterectomy")))
b <- fp(lv(rb), "Difference from\nmenstruating females", null = 0, logx = FALSE)
ex <- MN$exploratory %>% mutate(lab = c("Age at natural menopause,\nper 5 years later", "Hysterectomy versus\nnatural menopause", "Sex axis position,\nper SD")[seq_len(n())]) %>% mutate(lab = paste0(lab, " (", n, ")"))
c <- fp(lv(ex), "GrimAge2 acceleration (SD),\nfemales 50 to 79", null = 0, logx = FALSE)
ys <- data.frame(lab = sprintf("Per 5 years since\nnatural menopause (%s)", format(MN$e2d$n, big.mark = ",")), est = MN$e2d$est$est, lo = MN$e2d$est$lo, hi = MN$e2d$est$hi)
d <- fp(lv(ys), sprintf("Sex axis position, PC1 units (positive = toward males)\nWald p %.2f; Rao\u2013Scott p %.2f", MN$e2d$wald_p, MN$e2d$rao_scott_p), null = 0, logx = FALSE)
# secondary analysis panels: electrolyte check and off plane dysregulation
EC <- load_res("electrolyte_check"); cc5 <- EC$consistency[EC$consistency$term == "statusnatural", ]
pc5 <- cc5[cc5$set %in% CYCLES, ]; pl5 <- cc5[cc5$set == "Pooled", ]; ord5 <- c("Sodium", "Osmolality", "Calcium", "Bicarbonate", "Chloride", "Potassium")
pc5$biomarker <- factor(pc5$biomarker, levels = rev(ord5)); pl5$biomarker <- factor(pl5$biomarker, levels = rev(ord5))
e1p <- ggplot(pc5, aes(est, biomarker)) + geom_vline(xintercept = 0, linewidth = 0.3) + geom_point(colour = "grey65", size = 0.9, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_errorbarh(data = pl5, aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.45) + geom_point(data = pl5, size = 1.8) +
  labs(x = "Natural menopause minus menstruating (SD);\ngrey: each of ten cycles, black: pooled", y = NULL, title = "Electrolytes") + theme_pclt() + theme(plot.title = element_text(size = 6.5))
MNg <- load_res("menopause"); ccf <- MNg$e2c[MNg$e2c$outcome == "pc1", ]; sh5 <- EC$shift
s5 <- rbind(data.frame(lab = c("Natural, all 40 biomarkers", "Hysterectomy, all 40 biomarkers"), est = 100 * ccf$est / MNg$gap, lo = 100 * ccf$lo / MNg$gap, hi = 100 * ccf$hi / MNg$gap),
            data.frame(lab = c("Natural, without electrolytes", "Hysterectomy, without electrolytes"), est = sh5$pct, lo = sh5$pct_lo, hi = sh5$pct_hi))
e2p <- fp(lv(s5[c(1, 3, 2, 4), ]), "Shift toward the male trajectory\n(% of the young adult sex gap)", null = 0, logx = FALSE) + labs(title = "Sex axis without electrolytes") + theme(plot.title = element_text(size = 6.5))
OP <- load_res("meno_offplane")$estimates; OP <- OP[OP$outcome != "Standard dysregulation (whole population)", ]
OP$lab <- paste0(ifelse(OP$term == "statusnatural", "Natural", "Hysterectomy"), ", ", ifelse(grepl("menstruating", OP$outcome), "menstruating reference", "age and sex reference"))
fpl <- fp(lv(OP[order(OP$term != "statusnatural"), c("lab", "est", "lo", "hi")]), "Off plane dysregulation versus\nmenstruating females (SD)", null = 0, logx = FALSE) + labs(title = "Off plane dysregulation") + theme(plot.title = element_text(size = 6.5))
save_a4((a | b) / (c | d) / wrap_elements(full = (e1p | e2p) + plot_layout(widths = c(1, 1))) / fpl + plot_layout(heights = c(1, 1, 0.9, 0.45)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 8, face = "bold", family = FONT)), FIG("ED5"), content_h = 235)

######## ED6 what defines the ageing axis
AX <- load_res("axis_checks")
ca <- AX$check_a %>% mutate(lab = c("Core panel (40), 2011\u20132016", "Core plus folate and vitamin D (50), 2011\u20132016", "54 biomarker panel, 2013\u20132016", "54 panel minus folate and vitamin D, 2013\u20132016"))
a <- fp(lv(ca), "Displacement hazard ratio per SD")
cc <- AX$check_c %>% mutate(lab = c(anysup = "Any supplement", fasup = "Folic acid supplement", vdsup = "Vitamin D supplement")[exposure], comp = ifelse(outcome == "fvcomp", "Folate and vitamin D component", "Rest of the ageing axis"))
b <- fp2(lv(cc), "Supplement users minus non users (SD)", null = 0, logx = FALSE, cols = c("Folate and vitamin D component" = "black", "Rest of the ageing axis" = "grey60")) + guides(colour = guide_legend(ncol = 1))
lo <- AX$loo[AX$loo$left_out != "full", ]; lo$lab <- CORE_NAMES[lo$left_out]; lo <- lo[order(lo$est), ]; lo$lab <- factor(lo$lab, levels = lo$lab)
c <- ggplot(lo, aes(est, lab)) + geom_vline(xintercept = AX$loo$est[AX$loo$left_out == "full"], linetype = 2, linewidth = 0.3) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.3, colour = "grey50") + geom_point(size = 1.1) +
  labs(x = "Displacement hazard ratio per SD,\none biomarker left out", y = NULL) + theme_pclt()
gc <- AX$group %>% mutate(lab = c("All 40 biomarkers", "Without RDW, globulin, lymphocytes,\nMCHC and albumin", "Without these and glucose,\nHbA1c and urea"))
d <- fp(lv(gc), "Displacement hazard ratio per SD\n(group check)")
save_a4(((a / b / d) | c) + plot_annotation(tag_levels = "a"), FIG("ED6"), content_h = 200)

######## ED7 mortality details
MO <- load_res("mortality")
F <- MO$fifths %>% mutate(lab = paste0(sub("^(dysq|dispq)", "", term), " vs Q1"))
a <- fp2(lv(F[order(F$lab, decreasing = TRUE), ]), "Hazard ratio by fifth\n(adjusted for the other component)")
bd <- MO$bands %>% mutate(comp = ifelse(grepl("disp", term), "Displacement", "Dysregulation"), lab = paste(sub(".*band", "", sub(":.*", "", term)), "years"))
bd$lab <- sub(".*(0 to 5|5 to 10|over 10).*", "\\1 years", bd$term)
b <- fp2(lv(bd), "Hazard ratio per SD by follow up band")
sg <- MO$subgroups %>% mutate(comp = ifelse(term == "disp", "Displacement", "Dysregulation"), lab = group)
c <- fp2(lv(sg), "Hazard ratio per SD, joint model, by subgroup")
CB7 <- load_res("mortality_cboot")$intervals; cs <- data.frame(lab = c("Covariates", "+ displacement", "+ dysregulation", "+ both"), est = CB7$est, lo = CB7$lo, hi = CB7$hi)
d <- ggplot(lv(cs), aes(est, lab)) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35) + geom_point(size = 1.6) + labs(x = "Harrell's C (design based bootstrap interval)", y = NULL) + theme_pclt()
ws <- MO$winsorised %>% mutate(comp = ifelse(grepl("disp", term), "Displacement", "Dysregulation"), lab = ifelse(model == "alone", "Alone", "Joint model"))
e <- fp2(lv(ws), "Hazard ratio per SD, top 1% winsorised")
save_a4((a | b) / (c | (d / e)) + plot_annotation(tag_levels = "a"), FIG("ED7"), content_h = 185)

######## ED8 clock details
CB <- load_res("clocks_blood"); CD <- load_res("clocks_dnam")
m1 <- CB$pheno_primary$models; m2 <- CB$kdm$models
bp <- rbind(m1 %>% filter(model == "all three", term %in% c("disp", "dys")) %>% mutate(lab = "Blood PhenoAge (1999\u20132010)"),
            m1 %>% filter(model == "all three, displacement without PhenoAge markers", term %in% c("disp32", "dys")) %>% mutate(lab = "Blood PhenoAge, displacement without\nPhenoAge markers"),
            m2 %>% filter(model == "all three", term %in% c("disp", "dys")) %>% mutate(lab = "KDM (1999\u20132018)")) %>% mutate(comp = ifelse(term == "dys", "Dysregulation", "Displacement"))
a <- fp2(lv(bp), "Hazard ratio per SD beyond the clock")
pl <- CD$place %>% filter(clock != "DNAmTL") %>% mutate(ver = ifelse(version == "primary", "Primary", "Cell composition adjusted"))
b <- ggplot(pl, aes(r_disp, r_dys, shape = ver)) + geom_abline(linetype = 2, linewidth = 0.3) + geom_line(aes(group = clock), linewidth = 0.3, colour = "grey60") + geom_point(size = 1.6, fill = "white") +
  scale_shape_manual(values = c(1, 16), name = NULL) + ggrepel::geom_label_repel(data = pl[pl$ver == "Primary", ], aes(label = clock), size = TS, seed = 5, max.time = 10, max.iter = 50000, min.segment.length = 0, max.overlaps = Inf, label.size = 0, fill = alpha("white", 0.9), box.padding = 0.5, force = 10,
    nudge_x = ifelse(pl$clock[pl$ver == "Primary"] %in% c("Horvath", "SkinBlood", "Hannum"), 0.12, 0), nudge_y = ifelse(pl$clock[pl$ver == "Primary"] == "Horvath", 0.04, ifelse(pl$clock[pl$ver == "Primary"] == "SkinBlood", -0.02, 0))) +
  coord_equal(xlim = c(0, 0.35), ylim = c(0, 0.35)) + labs(x = "Correlation with displacement", y = "Correlation with dysregulation") + theme_pclt() + theme(legend.position = "top")
pub <- data.frame(clock = c("GrimAge", "Hannum", "PhenoAge"), est = c(1.50, 1.16, 1.13), lo = c(1.32, 1.07, 1.05), hi = c(1.71, 1.27, 1.21), src = "Published, NHANES 1999\u20132002")
pp <- rbind(CD$per5 %>% dplyr::select(clock, est, lo, hi) %>% mutate(src = "This study"), pub)
pp$lab <- factor(c(Horvath = "Horvath", Hannum = "Hannum", SkinBlood = "Skin and Blood", PhenoAge = "DNAm PhenoAge", GrimAge = "GrimAge", GrimAge2 = "GrimAge2")[pp$clock], levels = rev(c("Horvath", "Hannum", "Skin and Blood", "DNAm PhenoAge", "GrimAge", "GrimAge2")))
c <- ggplot(pp, aes(est, lab, shape = src)) + geom_vline(xintercept = 1, linewidth = 0.3) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35, position = position_dodge(.5)) +
  geom_point(size = 1.5, fill = "white", position = position_dodge(.5)) + scale_shape_manual(values = c(1, 16), name = NULL) + scale_x_log10() + labs(x = "Hazard ratio per 5 years of acceleration", y = NULL) + theme_pclt() + theme(legend.position = "top")
cdiff <- function(X, a, b, lab) { p <- X$point; B <- X$boot; data.frame(lab = lab, est = p[a] - p[b], lo = quantile(B[, a] - B[, b], .025), hi = quantile(B[, a] - B[, b], .975)) }
cdf <- rbind(cdiff(CB$c_pheno, 3, 2, "Dysregulation minus PhenoAge"), cdiff(CB$c_kdm, 3, 2, "Dysregulation minus KDM"), cdiff(CB$c_pheno, 4, 3, "PhenoAge and dysregulation\nminus dysregulation"),
             cdiff(CB$c_kdm, 4, 3, "KDM and dysregulation\nminus dysregulation"), cdiff(CB$c_pheno, 5, 4, "Adding displacement\n(PhenoAge sample)"), cdiff(CB$c_kdm, 5, 4, "Adding displacement\n(KDM sample)"))
d <- fp(lv(cdf), "Difference in Harrell's C (design based bootstrap)", null = 0, logx = FALSE, digits = 3)   # C differences are reported to 3 decimals
save_a4((a | b) / (c | d) + plot_annotation(tag_levels = "a"), FIG("ED8"), content_h = 170)

######## ED9 chronic disease (open symbols: bands reported in SD only under the Age Gap rule)
CH <- load_res("chronic"); R <- CH$results$free; L5 <- c("12-29", "30-44", "45-54", "55-64", "65-79")
T9 <- do.call(rbind, lapply(c("Female", "Male"), function(s) do.call(rbind, lapply(L5, function(b) { kd <- paste(s, "disp", b); kp <- paste(s, "plane", b); ka <- paste(s, "axis", b)
  dif <- R$rep[, kp] - R$rep[, ka]; ci <- quantile(dif, c(.025, .975), na.rm = TRUE)
  data.frame(sex = s, band = b, disp = R$est[[kd]], dlo = quantile(R$rep[, kd], .025, na.rm = TRUE), dhi = quantile(R$rep[, kd], .975, na.rm = TRUE), plane = R$est[[kp]], axis = R$est[[ka]],
             pass = ci[1] <= 0 & ci[2] >= 0 & CH$slope[b, s] >= 0.05) }))))
a <- ggplot(T9, aes(band, disp, colour = sex, shape = pass)) + geom_hline(yintercept = 0, linewidth = 0.3) + geom_errorbar(aes(ymin = dlo, ymax = dhi), width = 0, linewidth = 0.35, position = position_dodge(.5)) +
  geom_point(size = 1.8, fill = "white", stroke = 0.6, position = position_dodge(.5)) + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), labels = c(`TRUE` = "Years reportable", `FALSE` = "SD only (Age Gap rule)"), name = NULL) +
  scale_colour_manual(values = COL_SEX, name = NULL) + labs(x = "Age band (years)", y = "Displacement of the chronic disease free\npopulation versus size matched nulls (SD)") + theme_pclt() + theme(legend.position = "top", legend.box = "vertical")
T9l <- tidyr::pivot_longer(T9[, c("sex", "band", "plane", "axis")], c(plane, axis), names_to = "ver", values_to = "gap")
b <- ggplot(T9l, aes(band, gap, shape = ver, group = ver)) + geom_hline(yintercept = 0, linewidth = 0.3) + geom_point(size = 1.6, fill = "white") + geom_line(linewidth = 0.3) + facet_wrap(~sex) +
  scale_shape_manual(values = c(axis = 1, plane = 16), labels = c(axis = "Ageing axis only", plane = "Plane of both axes"), name = NULL) + labs(x = "Age band (years)", y = "Age Gap (years)") + theme_pclt() + theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1))
pv <- data.frame(cond = rep(c("Arthritis", "Cardiovascular disease", "Stroke", "COPD", "Cancer", "Diabetes"), each = 2), sex = rep(c("Female", "Male"), 6), v = 100 * as.vector(CH$prevalence_4564))
c <- ggplot(pv, aes(v, cond, fill = sex)) + geom_col(position = position_dodge(.75), width = 0.7) + scale_fill_manual(values = COL_SEX, name = NULL) + labs(x = "Weighted prevalence at 45 to 64 (%)", y = NULL) + theme_pclt() + theme(legend.position = "top")
RR <- CH$results; dd <- function(x, y, k1, k2) c(x$est[[k1]] - y$est[[k2]], quantile(x$rep[, k1] - y$rep[, k2], c(.025, .975), na.rm = TRUE))
avg <- function(x) { v <- (x$rep[, "Female disp 45-54"] - x$rep[, "Male disp 45-54"] + x$rep[, "Female disp 55-64"] - x$rep[, "Male disp 55-64"]) / 2
  c(mean(c(x$est[["Female disp 45-54"]] - x$est[["Male disp 45-54"]], x$est[["Female disp 55-64"]] - x$est[["Male disp 55-64"]])), quantile(v, c(.025, .975), na.rm = TRUE)) }
tt <- rbind(dd(RR$menstruating, RR$natural, "Female disp 45-54", "Female disp 45-54"), avg(RR$full_4564), avg(RR$cardiometabolic), avg(RR$no_arthritis))
tt <- data.frame(lab = c("Masking: menstruating minus postmenopausal\n(females 45 to 54)", "Disease mix: females minus males,\nfull definition", "Disease mix: cardiometabolic definition", "Disease mix: without arthritis"), est = tt[, 1], lo = tt[, 2], hi = tt[, 3])
d <- fp(lv(tt), "Difference in displacement (SD)", null = 0, logx = FALSE)
save_a4((a | b) / (c | d) + plot_annotation(tag_levels = "a"), FIG("ED9"), content_h = 170)

######## ED10 exposure screen robustness
SC <- load_res("screen")$summary; FU <- load_res("screen_followup"); OB <- load_res("obesity_youth")
W <- SC %>% filter(family == "screen", disc %in% TRUE) %>% mutate(comp = c(disp = "Displacement", dys = "Dysregulation", sexshift = "Sex axis shift")[outcome])
CC3 <- c(CC, "Sex axis shift" = "grey40")
a <- ggplot(W, aes(est_A, est_B, colour = comp, shape = factor(tier))) + geom_abline(linetype = 2, linewidth = 0.3) + geom_point(size = 1.1) + scale_colour_manual(values = CC3, name = NULL) +
  scale_shape_manual(values = c(16, 1), labels = c("Behaviour and social", "Chemicals"), name = NULL) + labs(x = "Discovery cycles (SD)", y = "Replication cycles (SD)") + theme_pclt() + theme(legend.position = "top", legend.box = "vertical", legend.spacing.y = unit(0, "mm"))
b <- ggplot(W %>% filter(!is.na(est_early), !is.na(est_late)), aes(est_early, est_late, colour = comp, shape = factor(tier))) + geom_abline(linetype = 2, linewidth = 0.3) + geom_point(size = 1.1) +
  scale_colour_manual(values = CC3, guide = "none") + scale_shape_manual(values = c(16, 1), guide = "none") + labs(x = "1999\u20132008 (SD)", y = "2009\u20132018 (SD)") + theme_pclt()
t1n <- c(t1_obesity = "Obesity", t1_phq10 = "Depression (PHQ-9 10+)", t1_phq_sd = "Depression score", t1_smoke_current = "Current smoking", t1_cot_active = "Cotinine 10+", t1_cot_active3 = "Cotinine 3+",
  t1_low_edu = "Low education", t1_low_income = "Low income", t1_sleep_long = "Long sleep", t1_sleep_short = "Short sleep", t1_inactive = "Physical inactivity", t1_food_insecure = "Food insecurity", t1_heavy_drink = "Heavy drinking")
S <- do.call(rbind, lapply(Filter(function(o) o$tier == 1, FU$followup), function(o) { L <- o$loo; l <- L[grepl("^loo_", L$version), ]
  data.frame(lab = paste0(t1n[o$exposure], " \u2192 ", c(disp = "displacement", dys = "dysregulation", sexshift = "sex axis")[o$outcome]), est = L$est[L$version == "full"], lo = min(l$est), hi = max(l$est)) }))
S <- S[order(S$est), ]; S$lab <- factor(S$lab, levels = S$lab)
c <- ggplot(S, aes(y = lab)) + geom_vline(xintercept = 0, linewidth = 0.3) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5, colour = "grey55") + geom_point(aes(x = est), size = 1.3) +
  labs(x = "Estimate (SD) and range over 40\nleave one biomarker out refits", y = NULL) + theme_pclt()
ao <- OB$clusters %>% mutate(lab = c(full = "All 40 biomarkers", cl_glyc = "Without glycaemic and renal", cl_red = "Without red cell, protein\nand inflammation", cl_grow = "Without growth and maturation")[version], comp = ifelse(sex == "Female", "Females", "Males"))
d <- fp2(lv(ao), "Obesity and displacement,\nEarly Adolescence (SD)", null = 0, logx = FALSE, cols = c(Females = unname(COL_SEX["Female"]), Males = unname(COL_SEX["Male"])))
hd <- SC %>% filter(exposure %in% c("t1_heavy_drink", "s_heavy_vs_current", "s_heavy_vs_abstainer"), outcome != "sexshift") %>%
  mutate(lab = c(t1_heavy_drink = "Everyone else (primary)", s_heavy_vs_current = "Other current drinkers", s_heavy_vs_abstainer = "Lifetime abstainers")[exposure],
         comp = c(disp = "Displacement", dys = "Dysregulation")[outcome], est = est_pooled, lo = est_pooled - 1.96 * se_pooled, hi = est_pooled + 1.96 * se_pooled)
hx <- FU$followup[["t1_heavy_drink dys"]]$loo; hx <- hx[hx$version == "cl_alc", ]
hd <- rbind(hd[, c("lab", "comp", "est", "lo", "hi")], data.frame(lab = "Everyone else, without alcohol\nsensitive markers", comp = "Dysregulation", est = hx$est, lo = hx$est - 1.96 * hx$se, hi = hx$est + 1.96 * hx$se))
e <- fp2(lv(hd), "Heavy drinking compared with ... (SD)", null = 0, logx = FALSE)
save_a4((a | b) / (c | (d / e)) + plot_layout(heights = c(0.8, 1.3)) + plot_annotation(tag_levels = "a"), FIG("ED10"), content_h = 230)
msg("Extended Data saved")
