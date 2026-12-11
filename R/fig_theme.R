suppressMessages({library(ggplot2); library(patchwork); library(ggrepel)})
# Figure font: one font for all figure text (axes, legends, titles and text inside panels), as Nature's
# figure guide asks. Set with the environment variable PCLT_FONT (default Arial); if that font is not
# installed, Liberation Sans is used, which has the same metrics as Arial, so the layout is identical.
FONT_REQUESTED <- Sys.getenv("PCLT_FONT", unset = "Arial")
FONT <- if (requireNamespace("systemfonts", quietly = TRUE) && FONT_REQUESTED %in% systemfonts::system_fonts()$family) FONT_REQUESTED else "Liberation Sans"
if (FONT != FONT_REQUESTED) message("Figure font: ", FONT_REQUESTED, " is not installed; using ", FONT, " (metric compatible with Arial)")
COL_SEX <- c(Female="#D55E00", Male="#0072B2")          # Okabe-Ito vermillion / blue
theme_pclt <- function(base=7) theme_classic(base_size=base, base_family=FONT) %+replace% theme(
  axis.line=element_line(linewidth=0.3, colour="grey20"), axis.ticks=element_line(linewidth=0.3, colour="grey20"),
  axis.text=element_text(size=base-1, colour="grey20"), axis.title=element_text(size=base),
  legend.title=element_text(size=base-1), legend.text=element_text(size=base-1), legend.key.size=unit(3,"mm"),
  legend.background=element_blank(), strip.background=element_blank(), strip.text=element_text(size=base, face="bold"),
  plot.tag=element_text(size=8, face="bold"), plot.margin=margin(2,4,2,2))
# A4 portrait page (210 x 297 mm), 15 mm margins, content 180 mm wide placed at the top
save_a4 <- function(p, file, content_h=170) {
  page <- wrap_elements(full = p) / plot_spacer() + plot_layout(heights = c(content_h, 267 - content_h)) &
    theme(plot.margin = margin(15, 15, 15, 15, "mm"))
  page[[1]] <- page[[1]] + theme(plot.margin = margin(0,0,0,0))
  ggsave(paste0(file, ".pdf"), page, width = 210, height = 297, units = "mm", device = cairo_pdf)
  ggsave(paste0(file, ".png"), page, width = 210, height = 297, units = "mm", dpi = 300, bg = "white") }
# significance encoding: filled = 95% interval excludes the null value, open = includes it
# the rule uses the limits at the reported precision (2 decimals), so that figures always match the reported intervals
sigshape <- function(lo, hi, null=0, digits=2) { lo <- round(lo, digits); hi <- round(hi, digits); ifelse(is.na(lo) | is.na(hi), 18, ifelse(lo > null | hi < null, 16, 21)) }
SIG_NOTE <- "Filled symbols: 95% interval excludes the null value (significant at the 5% level); open symbols: interval includes it"
# Text inside panels (geom_text, geom_label and ggrepel labels) uses the same font, so that figures render
# identically on any machine instead of falling back to the system's default sans serif font.
for (g in c("text", "label")) ggplot2::update_geom_defaults(g, list(family = FONT))
if (requireNamespace("ggrepel", quietly = TRUE)) for (g in c(ggrepel::GeomTextRepel, ggrepel::GeomLabelRepel)) g$default_aes$family <- FONT
