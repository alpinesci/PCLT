# =============================================================================
# 91_figures_main.R
# Main Figures 1 to 6 (A4, 180 mm content width), drawn only from saved result
# objects in output/results. Legends are written in the manuscript; explanatory notes are
# kept out of the figures. Filled symbols: 95% interval excludes the null value.
# Drawn only from output/results (Figure 4b from fig4b_density.rds).
# Output: output/figures/Figure1 to Figure6 (.pdf, .png)
# =============================================================================
source(file.path(Sys.getenv("PCLT_ROOT", getwd()), "R", "00_setup.R"))
source(P("R", "fig_theme.R"))
TS <- 6 / .pt; FIG <- function(n) file.path(DIR$figures, n)
lv <- function(d) { d$lab <- factor(d$lab, levels = rev(unique(d$lab))); d }
fp <- function(d, xlab, null = 1, logx = TRUE) { d$shp <- sigshape(d$lo, d$hi, null)
  g <- ggplot(d, aes(est, lab)) + geom_vline(xintercept = null, linewidth = 0.3, colour = "grey20") + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35) +
    geom_point(aes(shape = I(shp)), size = 1.5, fill = "white", stroke = 0.5) + labs(x = xlab, y = NULL) + theme_pclt(); if (logx) g <- g + scale_x_log10(); g }
CC <- c(Displacement = "#009E73", Dysregulation = "#CC79A7")
E1 <- load_res("e1"); C <- E1$C; BN <- load_res("boundaries"); RT <- load_res("rates"); DB <- load_res("distance_band")
bq <- apply(BN$participant[, grep("^b3", colnames(BN$participant))], 2, quantile, c(.025, .975), na.rm = TRUE)
bd <- data.frame(est = E1$b3, lo = bq[1, ], hi = bq[2, ])
sm <- do.call(rbind, lapply(c("Female", "Male"), function(s) { x <- C[C$sex == s, ]; data.frame(sex = s, age = x$age, PC1 = predict(loess(PC1 ~ age, x, weights = n, span = .3)), PC2 = predict(loess(PC2 ~ age, x, weights = n, span = .3))) }))

######## Figure 1
box <- data.frame(y = 4:1, txt = c(sprintf("40 routine blood biomarkers\n%s participants aged 12 to 79, NHANES 1999\u20132018", format(E1$n, big.mark = ",")),
  "Standardised within survey cycle;\nsurvey weighted means for each age and sex (136 cells)", "Principal component analysis of the cell means",
  "Life trajectory: sex axis (PC1) and ageing axis (PC2)\nfour life stages; displacement and dysregulation"))
a1 <- ggplot(box) + geom_tile(aes(x = 0, y = y), width = 1.9, height = 0.72, fill = "grey95", colour = "grey40", linewidth = 0.3) + geom_text(aes(x = 0, y = y, label = txt), size = TS, lineheight = 0.9) +
  geom_segment(data = data.frame(y = 4:2), aes(x = 0, xend = 0, y = y - 0.37, yend = y - 0.63), arrow = arrow(length = unit(1.3, "mm"), type = "closed"), linewidth = 0.3) +
  coord_cartesian(xlim = c(-1, 1), ylim = c(0.55, 4.45)) + theme_void() + theme(plot.tag = element_text(size = 8, face = "bold", family = FONT))
lab <- sm %>% filter(age %in% c(12, 20, 40, 60, 79))
b1 <- ggplot(C, aes(PC1, PC2, colour = sex)) + geom_point(size = 0.7, alpha = 0.45) + geom_path(data = sm, linewidth = 0.6, arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
  ggrepel::geom_label_repel(data = lab, aes(label = age), size = TS, show.legend = FALSE, max.time = 10, max.iter = 50000, min.segment.length = Inf, seed = 4, box.padding = 0.3, force = 2, max.overlaps = Inf,
                            nudge_x = ifelse(lab$sex == "Male", 0.9, -0.7), label.size = 0, fill = alpha("white", 0.8), label.padding = 0.1) +
  scale_colour_manual(values = COL_SEX, name = NULL) + labs(x = sprintf("Sex axis, PC1 (%.0f%%)", 100 * E1$ve[1]), y = sprintf("Ageing axis, PC2 (%.0f%%)", 100 * E1$ve[2])) + theme_pclt() + theme(legend.position = c(.86, .1))
cyl <- do.call(rbind, lapply(seq_len(nrow(E1$cyc_agree)), function(i) { r <- E1$cyc_agree[i, ]; d <- data.frame(age = r$age[[1]], PC1 = r$PC1[[1]], PC2 = r$PC2[[1]]); d <- d[order(d$age), ]
  data.frame(cycle = r$cycle, sex = r$sex, age = d$age, PC1 = predict(loess(PC1 ~ age, d, span = .4)), PC2 = predict(loess(PC2 ~ age, d, span = .4))) }))
c1 <- ggplot(cyl, aes(PC1, PC2, colour = sex)) + geom_path(aes(group = interaction(cycle, sex)), linewidth = 0.25, alpha = 0.55) + geom_path(data = sm, aes(group = sex), linewidth = 0.9, colour = "black") +
  geom_path(data = sm, aes(group = sex, colour = sex), linewidth = 0.5) + scale_colour_manual(values = COL_SEX, name = NULL) + labs(x = "Sex axis, PC1", y = "Ageing axis, PC2") + theme_pclt() + theme(legend.position = c(.86, .1))
KC <- load_res("knhanes_compare"); k <- KC$primary$overlay
kl <- rbind(data.frame(sex = k$sex, PC1 = k$nPC1, PC2 = k$nPC2, src = "NHANES 1999\u20132018"), data.frame(sex = k$sex, PC1 = k$kPC1, PC2 = k$kPC2, src = "KNHANES 1998\u20132020 (rotated)"))
d1 <- ggplot(kl, aes(PC1, PC2, colour = sex, shape = src)) + geom_point(size = 0.9) + scale_shape_manual(values = c(1, 16), name = NULL) +
  scale_colour_manual(values = c(F = unname(COL_SEX["Female"]), M = unname(COL_SEX["Male"])), labels = c("Female", "Male"), name = NULL) +
  labs(x = "Sex axis (12 shared biomarkers)", y = "Ageing axis (12 shared biomarkers)") + theme_pclt() + theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"))
save_a4((a1 | b1) / (c1 | d1) + plot_layout(heights = c(1, 1.05)) + plot_annotation(tag_levels = "a"), FIG("Figure1"), content_h = 185)

######## Figure 2
MP <- load_res("menopause")$prevalence; pr <- function(a) round(MP$prev[MP$age == a])
dd <- E1$dist %>% left_join(DB, by = "age")
a2 <- ggplot(dd, aes(age, d)) + annotate("rect", xmin = bd$est[2], xmax = bd$est[3], ymin = -Inf, ymax = Inf, fill = unname(COL_SEX["Female"]), alpha = 0.10) +
  geom_rect(data = bd, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey55", alpha = 0.35) + geom_vline(data = bd, aes(xintercept = est), linewidth = 0.3, linetype = 2) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey60", alpha = 0.45) + geom_point(size = 0.9) + geom_line(aes(y = fit), linewidth = 0.6) +
  annotate("text", x = c(14.6, 31, 49.5, 67), y = max(dd$d) * 1.08, label = c("Early\nAdolescence", "Sexual\nDivergence", "Sexual\nConvergence", "Late\nAdulthood"), size = TS, lineheight = 0.85) +
  annotate("text", x = 58, y = 5.3, hjust = 0, label = sprintf("Menopause prevalence:\n%d%% at 40, %d%% at 59", pr(40), pr(59)), size = TS, lineheight = 0.85, colour = unname(COL_SEX["Female"])) +
  scale_x_continuous(breaks = seq(10, 80, 10)) + labs(x = "Age (years)", y = "Male\u2013female distance\n(variance weighted PC units)") + theme_pclt()
DR <- load_res("drivers"); elec <- c("Osmolality", "Sodium", "Bicarbonate", "Chloride", "Potassium", "Calcium")
sel <- unique(unlist(lapply(rownames(DR$obs), function(r) { o <- DR$obs[r, ]; sig <- DR$lo[r, ] > 0 | DR$hi[r, ] < 0; kk <- order(-abs(o)); names(o)[kk[sig[kk]][1:5]] })))
H <- do.call(rbind, lapply(rownames(DR$obs), function(r) data.frame(col = r, v = sel, est = DR$obs[r, sel], sig = (DR$lo[r, sel] > 0 | DR$hi[r, sel] < 0))))
H$sex <- ifelse(grepl("Female", H$col), "Female", "Male"); H$b <- factor(c("17" = "17.7 y", "44" = "44.3 y", "54" = "54.6 y")[sub(".* ", "", H$col)], levels = c("17.7 y", "44.3 y", "54.6 y"))
H$name <- CORE_NAMES[H$v]; H$name2 <- ifelse(H$name %in% elec, paste0(H$name, " \u2020"), H$name); ordv <- H %>% group_by(name2) %>% summarise(m = max(abs(est))) %>% arrange(m)
H$name2 <- factor(H$name2, levels = ordv$name2); H$estc <- pmax(pmin(H$est, 1), -1)
b2 <- ggplot(H, aes(b, name2, fill = estc)) + geom_tile(colour = "white", linewidth = 0.3) + geom_point(data = H[H$sig, ], size = 0.6) + facet_wrap(~sex) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), breaks = c(-1, -.5, 0, .5, 1), labels = c("\u2264 -1", "-0.5", "0", "0.5", "\u2265 1"), name = "Change\n(SD)") +
  labs(x = "Life stage boundary", y = NULL) + theme_pclt() + theme(axis.text.y = element_text(colour = ifelse(levels(H$name2) %in% paste0(elec, " \u2020"), "grey55", "grey20")))
cv <- RT$curve; cv$edge <- cv$sex == "Male" & cv$age >= 76
c2 <- ggplot(cv, aes(age, rate, colour = sex, fill = sex)) + geom_vline(xintercept = bd$est, linetype = 3, linewidth = 0.3) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
  geom_line(data = cv[!cv$edge, ], linewidth = 0.6) + geom_line(data = cv[cv$sex == "Male" & cv$age >= 75, ], linewidth = 0.6, linetype = 3) +
  scale_colour_manual(values = COL_SEX, name = NULL) + scale_fill_manual(values = COL_SEX, name = NULL) + scale_x_continuous(breaks = seq(10, 80, 10)) +
  labs(x = "Age (years)", y = "Rate of physiological change\n(trajectory distance per year)") + theme_pclt() + theme(legend.position = c(.85, .85))
ra <- RT$median_ratios; ra$lab <- sub(": ", ":\n", sub(" vs ", "\nvs ", ra$ratio)); ra <- lv(ra)
d2 <- fp(ra, "Ratio of rates (log scale)") + scale_x_log10(breaks = c(0.5, 1, 2, 4, 8))
save_a4(wrap_elements(full = a2 + labs(tag = "a")) / wrap_elements(full = (b2 + labs(tag = "b") | (c2 + labs(tag = "c")) / (d2 + labs(tag = "d")) + plot_layout(heights = c(1.2, 1))) + plot_layout(widths = c(1, 1.3))) +
          plot_layout(heights = c(0.8, 1.6)), FIG("Figure2"), content_h = 230)

######## Figure 3
MN <- load_res("menopause"); KM <- load_res("knhanes_meno"); g <- MN$gap
prv <- rbind(MN$prevalence %>% filter(age >= 30, age <= 70) %>% transmute(age, prev, country = "NHANES"), KM$prevalence %>% transmute(age, prev, country = "KNHANES"))
a3 <- ggplot(prv, aes(age, prev, shape = country, linetype = country)) + annotate("rect", xmin = bd$est[2], xmax = bd$est[3], ymin = -Inf, ymax = Inf, fill = unname(COL_SEX["Female"]), alpha = 0.10) +
  annotate("text", x = mean(bd$est[2:3]), y = 104, label = "Sexual Convergence", size = TS) + geom_line(linewidth = 0.35) + geom_point(size = 1, fill = "white") +
  scale_shape_manual(values = c(21, 16), name = NULL) + scale_linetype_manual(values = c(2, 1), name = NULL) + labs(x = "Age (years)", y = "Females without periods after\nmenopause or hysterectomy (%)") + theme_pclt() + theme(legend.position = c(.2, .75))
cc <- MN$e2c[MN$e2c$outcome == "pc1", ]; N12 <- KC$nhanes12_menopause$shift
sh <- rbind(data.frame(lab = c("NHANES, core panel: natural", "NHANES, core panel: hysterectomy"), est = 100 * cc$est / g, lo = 100 * cc$lo / g, hi = 100 * cc$hi / g),
            data.frame(lab = c("NHANES, 12 shared: natural", "NHANES, 12 shared: hysterectomy"), est = N12$est, lo = N12$est - 1.96 * N12$se, hi = N12$est + 1.96 * N12$se),
            data.frame(lab = c("KNHANES, 12 shared: natural", "KNHANES, 12 shared: surgical"), est = KM$shift$est, lo = KM$shift$est - 1.96 * KM$shift$se, hi = KM$shift$est + 1.96 * KM$shift$se))
sh <- lv(sh[c(1, 3, 5, 2, 4, 6), ])
b3 <- fp(sh, "Shift towards the male trajectory, females 40 to 60\n(% of the young adult sex gap)", null = 0, logx = FALSE)
SCc <- c("Menstruating" = "#E69F00", "Natural menopause" = "#D55E00", "Hysterectomy" = "#CC79A7", "Surgical menopause" = "#CC79A7")
pbin <- function(B, ttl) ggplot(B, aes(a, mu, colour = status)) + geom_line(linewidth = 0.4) + geom_pointrange(aes(ymin = mu - 1.96 * se, ymax = mu + 1.96 * se), size = 0.15, linewidth = 0.35, fatten = 2) +
  scale_colour_manual(values = SCc, breaks = c("Menstruating", "Natural menopause", "Hysterectomy", "Surgical menopause"), name = NULL) +
  labs(title = ttl, x = "Age (years)", y = "Sex axis position\n(% of sex gap; higher = closer to males)") + theme_pclt() + theme(legend.position = "bottom", plot.title = element_text(size = 7, face = "bold", hjust = 0.5))
c3 <- pbin(MN$status_bins, "NHANES (United States), core panel"); d3 <- pbin(KM$status_bins %>% mutate(status = as.character(status)), "KNHANES (Korea), 12 shared biomarkers")
dr <- MN$e2a$curves %>% mutate(e = 100 * est / g, lo = 100 * (est - 1.96 * se) / g, hi = 100 * (est + 1.96 * se) / g)
e3 <- ggplot(dr, aes(age, e, colour = group, fill = group)) + annotate("rect", xmin = 50, xmax = 55, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.6) +
  annotate("text", x = 49.6, y = max(dr$hi) * 0.9, hjust = 1, label = "Shaded from 50:\nincludes women\nin the transition", size = TS, lineheight = 0.85) +
  geom_hline(yintercept = 0, linewidth = 0.3) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) + geom_line(linewidth = 0.6) +
  scale_colour_manual(values = c("Menstruating females" = unname(COL_SEX["Female"]), Males = unname(COL_SEX["Male"])), name = NULL) +
  scale_fill_manual(values = c("Menstruating females" = unname(COL_SEX["Female"]), Males = unname(COL_SEX["Male"])), name = NULL) +
  labs(x = "Age (years)", y = "Change in sex axis position since 40\n(% of the young adult sex gap)") + theme_pclt() + theme(legend.position = "bottom")
hb <- MN$e2b; hb$lab <- paste0(ifelse(hb$term == "grpcurrent", "Current", "Past"), ", ", c("direct questions, 1999 to 2012" = "direct questions", "prescriptions, 1999 to 2018" = "prescriptions",
  "prescriptions, natural menopause, adjusted for years since menopause" = "natural menopause*")[hb$source])
hb <- hb[!(hb$term == "grppast" & grepl("natural", hb$source)), ]; hb <- hb[order(hb$term), ]
f3h <- fp(lv(data.frame(lab = hb$lab, est = 100 * hb$est / g, lo = 100 * hb$lo / g, hi = 100 * hb$hi / g)), "Hormone therapy vs never users\n(% of young adult sex gap)", null = 0, logx = FALSE)
dy <- MN$e2c[MN$e2c$outcome == "dys", ]; g3 <- fp(lv(data.frame(lab = c("Natural menopause", "Hysterectomy"), est = dy$est, lo = dy$lo, hi = dy$hi)), "Dysregulation versus\nmenstruating females (SD)", null = 0, logx = FALSE)
save_a4((a3 | b3) / (c3 | d3) / ((e3 | f3h | g3) + plot_layout(widths = c(1, 1.1, 0.75))) + plot_layout(heights = c(0.9, 1.05, 1)) + plot_annotation(tag_levels = "a"), FIG("Figure3"), content_h = 240)

######## Figure 4
FB <- load_res("fig4b_density"); MO <- load_res("mortality")
t <- seq(0, 1, .01); cur <- data.frame(x = 4 * t - 2 * t^2, y = 3 * t); nx <- c(diff(cur$y), diff(cur$y)[100]); ny <- -c(diff(cur$x), diff(cur$x)[100]); nn <- sqrt(nx^2 + ny^2); w <- 0.22
band <- rbind(data.frame(x = cur$x + w * nx / nn, y = cur$y + w * ny / nn), data.frame(x = rev(cur$x - w * nx / nn), y = rev(cur$y - w * ny / nn)))
p0 <- c(1.28, 1.2); p1 <- cur[72, ]; outs <- data.frame(x = p0[1] + c(0.75, -0.55, 0.55, -0.35), y = p0[2] + c(-0.35, 0.45, 0.5, -0.6))
a4 <- ggplot() + geom_polygon(data = band, aes(x, y), fill = "grey88", colour = NA) + geom_path(data = cur, aes(x, y), linewidth = 0.6, colour = "grey40") +
  annotate("point", x = p0[1], y = p0[2], size = 2, colour = "grey20") + annotate("point", x = p1$x, y = p1$y, size = 2, shape = 21, fill = "white") +
  annotate("segment", x = p0[1], y = p0[2], xend = p1$x, yend = p1$y, arrow = arrow(length = unit(1.3, "mm"), type = "closed"), linewidth = 0.4) +
  geom_segment(data = outs, aes(x = p0[1], y = p0[2], xend = x, yend = y), arrow = arrow(length = unit(1.2, "mm")), linewidth = 0.35, linetype = 2) + geom_point(data = outs, aes(x, y), shape = 24, size = 1.6, fill = "black") +
  annotate("text", x = p1$x - 0.08, y = p1$y + 0.25, label = "Displacement: further along\nthe band of typical profiles", size = TS, hjust = 1, lineheight = 0.9) +
  annotate("text", x = 2.35, y = 0.55, label = "Dysregulation: unusual profiles\noff the band, in many directions", size = TS, lineheight = 0.9) +
  annotate("text", x = 0.1, y = 2.95, label = "Typical profile at each age", size = TS, hjust = 0) + coord_cartesian(xlim = c(0, 3.3), ylim = c(0, 3.1)) +
  labs(x = "Sex axis", y = "Ageing axis") + theme_pclt() + theme(axis.text = element_blank(), axis.ticks = element_blank())
b4 <- ggplot(FB$hex, aes(x, y)) + geom_hex(aes(fill = count, width = width, height = height), stat = "identity") + scale_fill_gradient(low = "grey88", high = "grey25", trans = "log10", name = "n") +
  geom_path(data = FB$contours, aes(group = group), colour = "black", linewidth = 0.2) + geom_line(data = FB$line, colour = unname(COL_SEX["Female"]), linewidth = 0.5) +
  labs(x = "Displacement (SD)", y = "Dysregulation (SD)", title = sprintf("r = %.2f; age and sex explain %.1f%% of dysregulation", E1$cor_disp_dys, 100 * E1$r2_dys_agesex)) + theme_pclt() + theme(plot.title = element_text(size = 6, hjust = 0))
mm <- MO$main %>% filter(analysis %in% c("Primary", "Cycle as covariate", "First 3 years")) %>%
  mutate(lab = ifelse(analysis == "Primary", ifelse(model == "alone", "Alone", "Joint model"), paste0("Joint, ", tolower(analysis))), comp = ifelse(term == "disp", "Displacement", "Dysregulation")) %>% filter(!(analysis != "Primary" & model == "alone"))
c4 <- ggplot(lv(mm), aes(est, lab, colour = comp)) + geom_vline(xintercept = 1, linewidth = 0.3) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35, position = position_dodge(.5)) +
  geom_point(size = 1.5, position = position_dodge(.5)) + scale_colour_manual(values = CC, name = NULL) + scale_x_log10() + labs(x = "Hazard ratio per SD", y = NULL) + theme_pclt() + theme(legend.position = "top")
cz <- MO$cause %>% mutate(lab = sprintf("%s (%d)", cause, deaths), comp = ifelse(term == "disp", "Displacement", "Dysregulation"), shp = ifelse(holm < 0.05, 16, 21))
d4 <- ggplot(lv(cz), aes(est, lab, colour = comp)) + geom_vline(xintercept = 1, linewidth = 0.3) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.35, position = position_dodge(.6)) +
  geom_point(aes(shape = I(shp)), size = 1.5, fill = "white", stroke = 0.5, position = position_dodge(.6)) + scale_colour_manual(values = CC, name = NULL) + scale_x_log10() +
  labs(x = "Hazard ratio per SD, joint model", y = NULL) + theme_pclt() + theme(legend.position = "top")
XC <- load_res("mortality_crossclass"); n9 <- XC$nine; n9$d <- factor(sub(" .*", "", n9$group), levels = c("D1", "D2", "D3")); n9$y <- factor(sub(".* ", "", n9$group), levels = c("Y1", "Y2", "Y3"))
m10 <- XC$mort10; m10$d <- factor(sub(" .*", "", m10$group), levels = c("D1", "D2", "D3")); m10$y <- factor(sub(".* ", "", m10$group), levels = c("Y1", "Y2", "Y3"))
lx <- scale_x_discrete(labels = c("Lowest", "Middle", "Highest")); ly <- scale_y_discrete(labels = c("Lowest", "Middle", "Highest"))
e4a <- ggplot(n9, aes(d, y, fill = log(est))) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = sprintf("%.2f\n(%.2f\u2013%.2f)", est, lo, hi)), size = TS, lineheight = 0.85) +
  scale_fill_gradient(low = "white", high = "#B2182B", guide = "none") + lx + ly + labs(x = "Displacement (third)", y = "Dysregulation (third)", title = "Hazard ratio versus lowest third of both") + theme_pclt() + theme(plot.title = element_text(size = 7, hjust = 0.5))
e4b <- ggplot(m10, aes(d, y, fill = mort10)) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = sprintf("%.1f%%", mort10)), size = TS) + facet_wrap(~sex) +
  scale_fill_gradient(low = "white", high = "#B2182B", guide = "none") + lx + ly + labs(x = "Displacement (third)", y = "Dysregulation (third)", title = "Model based 10 year mortality from age 60") + theme_pclt() + theme(plot.title = element_text(size = 7, hjust = 0.5))
e4 <- wrap_elements(full = (e4a | e4b) + plot_layout(widths = c(1, 1.7)))
save_a4(wrap_elements(full = (a4 + labs(tag = "a") | b4 + labs(tag = "b"))) / wrap_elements(full = (c4 + labs(tag = "c") | d4 + labs(tag = "d"))) / (e4 + labs(tag = "e")) +
          plot_layout(heights = c(0.85, 1.15, 0.75)) & theme(plot.tag = element_text(size = 8, face = "bold", family = FONT)), FIG("Figure4"), content_h = 240)

######## Figure 5
CD <- load_res("clocks_dnam"); cm <- CD$map
cm$type <- factor(c(rep("Age trained (DNA methylation)", 3), rep("Mortality or pace trained (DNA methylation)", 4), rep("Blood chemistry clocks", 2)),
                  levels = c("Age trained (DNA methylation)", "Mortality or pace trained (DNA methylation)", "Blood chemistry clocks"))
cm$label <- c("Horvath", "Hannum", "Skin and Blood", "DNAm PhenoAge", "GrimAge", "GrimAge2", "DunedinPoAm", "Blood PhenoAge", "KDM")
a5 <- ggplot(cm, aes(r_disp, r_dys)) + geom_abline(aes(slope = 1, intercept = 0, linetype = "Equal alignment"), linewidth = 0.3, colour = "grey50") + scale_linetype_manual(values = 2, name = NULL) +
  geom_errorbar(aes(ymin = lo_y, ymax = hi_y), width = 0, linewidth = 0.3, colour = "grey40") + geom_errorbarh(aes(xmin = lo_d, xmax = hi_d), height = 0, linewidth = 0.3, colour = "grey40") +
  geom_point(aes(size = hr, shape = type, fill = type), stroke = 0.5) +
  ggrepel::geom_label_repel(aes(label = sprintf("%s (HR %.2f)", label, hr)), size = TS, seed = 7, max.time = 10, max.iter = 50000, min.segment.length = 0, box.padding = 0.5, point.padding = 0.4, label.size = 0, fill = alpha("white", 0.9),
    force = 12, force_pull = 0.5, max.overlaps = Inf, segment.size = 0.25, segment.colour = "grey40",
    nudge_x = c(0.16, 0.08, 0.16, -0.14, -0.12, 0.10, 0.12, -0.12, -0.12), nudge_y = c(0.03, 0.07, -0.025, 0.05, 0.03, 0.02, -0.04, 0, 0)) +   # order: Horvath, Hannum, Skin and Blood, DNAm PhenoAge, GrimAge, GrimAge2, DunedinPoAm, Blood PhenoAge, KDM
  scale_shape_manual(values = c(21, 24, 22), name = NULL) + scale_fill_manual(values = c("grey80", "black", "white"), name = NULL) + scale_size(range = c(1.3, 4), name = "Mortality hazard\nratio per SD") +
  guides(shape = guide_legend(override.aes = list(size = 2.2, fill = c("grey80", "black", "white"))), fill = "none", size = guide_legend(override.aes = list(shape = 21, fill = "grey60"))) +
  coord_equal(xlim = c(0, 0.75), ylim = c(0, 0.75)) + labs(x = "Correlation with displacement", y = "Correlation with dysregulation") + theme_pclt() + theme(legend.position = "right")
mo <- CD$mortality; fu <- CD$followup; pick <- function(model, term) { r <- mo[mo$model == model & mo$term == term, ]; c(r$est, r$lo, r$hi) }
ib <- fu$interaction$by_group
dz <- rbind(c("Alone", pick("dys alone", "dys")), c("+ GrimAge2", pick("GrimAge2 + dys", "dys")),
  c("+ GrimAge2 and blood PhenoAge", unlist(fu$grimage2_phenoage[fu$grimage2_phenoage$term == "dys", c("est", "lo", "hi")])),
  c("+ GrimAge2 and its ten DNAm surrogates", unlist(fu$surrogates[1, c("est", "lo", "hi")])), c("+ GrimAge2, deaths after 5 years", unlist(fu$exclude_first_5[, c("est", "lo", "hi")])),
  c("+ GrimAge2 and eGFR", unlist(fu$egfr[fu$egfr$term == "dys", c("est", "lo", "hi")])),
  c("+ GrimAge2, with chronic disease", unlist(ib[ib$chronic == 1, c("est", "lo", "hi")])), c("+ GrimAge2, without chronic disease", unlist(ib[ib$chronic == 0, c("est", "lo", "hi")])))
dz <- data.frame(lab = dz[, 1], est = as.numeric(dz[, 2]), lo = as.numeric(dz[, 3]), hi = as.numeric(dz[, 4]))
b5 <- fp(lv(dz), "Dysregulation hazard ratio per SD")
save_a4(a5 / b5 + plot_layout(heights = c(1.5, 0.9)) + plot_annotation(tag_levels = "a"), FIG("Figure5"), content_h = 175)

######## Figure 6
SC <- load_res("screen")$summary; FU <- load_res("screen_followup"); OB <- load_res("obesity_youth")
t1n <- c(t1_obesity = "Obesity", t1_phq10 = "Depression (PHQ-9 10 or more)", t1_phq_sd = "Depression score (per SD)", t1_smoke_current = "Current smoking", t1_cot_active = "Cotinine 10 ng/mL or more",
  t1_low_edu = "Low education", t1_low_income = "Low income (per SD)", t1_sleep_long = "Long sleep", t1_sleep_short = "Short sleep", t1_inactive = "Physical inactivity",
  t1_food_insecure = "Food insecurity", t1_heavy_drink = "Heavy drinking", t1_uninsured = "Uninsured", t1_cannabis_month = "Cannabis, past month")
chem <- rbind(c("URXDHB", "Butadiene metabolite (DHBMA)", "Volatile organic compounds"), c("URXMB3", "Butadiene metabolite (MHBMA3)", "Volatile organic compounds"),
  c("URXAAM", "Acrylamide metabolite (AAMA)", "Volatile organic compounds"), c("URXCEM", "Acrolein metabolite (CEMA)", "Volatile organic compounds"),
  c("URXHPM", "Acrolein metabolite (3HPMA)", "Volatile organic compounds"), c("URXPMM", "Crotonaldehyde metabolite (HPMMA)", "Volatile organic compounds"),
  c("URXMAD", "Styrene or ethylbenzene metabolite", "Volatile organic compounds"), c("URXNAL", "Tobacco nitrosamine metabolite (NNAL)", "Tobacco specific"),
  c("URXP17", "PAH metabolite (9-hydroxyfluorene)", "PAHs"), c("URXUCO", "Cobalt, urine", "Metals"), c("URXUUR", "Uranium, urine", "Metals"), c("URXUCD", "Cadmium, urine", "Metals"),
  c("LBXBSE", "Selenium, blood", "Metals"), c("LBXPFOA", "PFOA", "PFAS"), c("LBXPFOS", "PFOS", "PFAS"), c("LBXPFHS", "PFHxS", "PFAS"))
cmap <- setNames(chem[, 2], chem[, 1]); cls <- setNames(chem[, 3], chem[, 1])
H6 <- SC %>% filter(family == "screen", repl, label == "Relevant", outcome != "sexshift", exposure != "t1_cot_active3") %>%
  mutate(name = ifelse(exposure %in% names(t1n), t1n[exposure], cmap[exposure]), grp = ifelse(tier == 1, "Behaviour and social", cls[exposure]),
         out = factor(c(disp = "Displacement", dys = "Dysregulation")[outcome], levels = c("Displacement", "Dysregulation")),
         txt = sprintf("%.2f%s", est_pooled, ifelse(outcome == "disp" & exposure %in% c("t1_smoke_current", "t1_cot_active"), " \u2020", "")))
invariant(!any(is.na(H6$name)), "every relevant exposure in Figure 6a has a label")
ord <- H6 %>% group_by(name) %>% summarise(m = max(abs(est_pooled))) %>% arrange(m); H6$name <- factor(H6$name, levels = ord$name)
H6$grp <- factor(H6$grp, levels = c("Behaviour and social", "Volatile organic compounds", "Tobacco specific", "PAHs", "Metals", "PFAS"))
GR <- expand.grid(name = levels(H6$name), out = levels(H6$out)) %>% left_join(H6 %>% dplyr::select(name, out) %>% mutate(has = 1), by = c("name", "out")) %>% filter(is.na(has)) %>%
  left_join(H6 %>% distinct(name, grp), by = "name"); GR$name <- factor(GR$name, levels = levels(H6$name))
a6 <- ggplot(H6, aes(out, name)) + geom_tile(data = GR, aes(colour = "Not replicated, or below 0.10 SD"), fill = "grey90", linewidth = 0) + geom_tile(aes(fill = est_pooled), colour = "white", linewidth = 0.3) +
  geom_text(aes(label = txt), size = TS) + scale_colour_manual(values = "grey90", name = NULL) + guides(colour = guide_legend(override.aes = list(fill = "grey90", colour = "grey90"))) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-0.3, 0.3), name = "Association\n(SD)") + facet_grid(grp ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = NULL, y = NULL) + theme_pclt() + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 6, hjust = 1))
S <- FU$scale %>% filter(scale == "within stage"); pick6 <- list(c("t1_phq10", "dys"), c("t1_phq10", "disp"), c("t1_heavy_drink", "dys"), c("t1_low_edu", "dys"), c("t1_inactive", "disp"), c("t1_smoke_current", "dys"))
G <- do.call(rbind, lapply(pick6, function(k) S %>% filter(exposure == k[1], outcome == k[2]) %>% transmute(stage, est, exposure = t1n[k[1]], outcome = c(disp = "Displacement", dys = "Dysregulation")[k[2]])))
G$stage <- factor(G$stage, levels = c("EA", "SD", "SC", "LA")); G$id <- paste(G$exposure, G$outcome)
b6 <- ggplot(G, aes(stage, est, group = id, colour = outcome, shape = exposure)) + geom_hline(yintercept = 0, linewidth = 0.3) + geom_line(linewidth = 0.4) + geom_point(size = 1.5, fill = "white", stroke = 0.5) +
  scale_colour_manual(values = CC, name = NULL) + scale_shape_manual(values = c(16, 1, 17, 15, 2), name = NULL) + scale_x_discrete(drop = FALSE, labels = c("Early\nAdolescence", "Sexual\nDivergence", "Sexual\nConvergence", "Late\nAdulthood")) +
  labs(x = NULL, y = "Association (SD, standardised\nwithin life stage)") + theme_pclt() + theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm")) + guides(shape = guide_legend(ncol = 2), colour = guide_legend(ncol = 2))
ea <- OB$early_adolescence; st <- OB$stage
ob <- data.frame(lab = c("Early Adolescence, females", "Early Adolescence, males", "Early Adolescence, both sexes", "Sexual Divergence", "Sexual Convergence", "Late Adulthood"),
  est = c(ea$est[ea$group == "Female"], ea$est[ea$group == "Male"], st$est[1:4]), lo = c(ea$lo[ea$group == "Female"], ea$lo[ea$group == "Male"], st$lo[1:4]), hi = c(ea$hi[ea$group == "Female"], ea$hi[ea$group == "Male"], st$hi[1:4]))
c6 <- fp(lv(ob), "Obesity and displacement (SD)", null = 0, logx = FALSE)
save_a4(wrap_elements(full = a6 + labs(tag = "a") + theme(plot.margin = margin(2, 40, 2, 2))) / wrap_elements(full = (b6 + labs(tag = "b") | c6 + labs(tag = "c")) + plot_layout(widths = c(1.2, 1))) +
          plot_layout(heights = c(1.2, 1)), FIG("Figure6"), content_h = 215)
msg("Main figures saved")
