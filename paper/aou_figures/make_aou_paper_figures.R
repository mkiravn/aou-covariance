# Supplementary figures for the glitch paper from the All of Us analysis, in the
# style of the UK Biobank ones (ukb/publication/make_paper_figures.R): Fira Sans,
# full width 7.08 in, four panels per row, bold lowercase panel tags, shaded
# glitch region s in [0.02, 0.05], the full-sib (FS) fit only (HS and one-slope-plus-offsets fits dropped), in the paper's class colour,
# a dashed slope line with its value printed.
#
# Kept from the All of Us panels, unlike the UKB figures:
#   - +/-1 SE delete-block jackknife bars on every bin mean. They do not set the
#     y axis, which is fitted to the points and lines as for UKB; a bar that
#     runs past the panel is clipped there.
#   - parent-offspring bins as triangles (in no fit).
#   - the dashed line is h2_Unrel, this cohort's own slope from unrelated pairs
#     (s < 0.02, through the origin), not an external LDSC estimate.
#
# Data: tables/ (exported by aou-covariance notebooks/11c_slide_panels.ipynb):
# <stem>_points.csv (x, y, se, n_pairs, group), <stem>_fits.csv (model,
# segment, x, y) and panel_params.csv (h2_unrel). Nothing is re-estimated here.
#
#   Rscript make_aou_paper_figures.R
# writes paper_figures/figS_empirical_aou_*.{pdf,png} and paper_figures/supplementary_panels_aou.csv

invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # or the key's ± and en dash print as ".."
setwd(path.expand(Sys.getenv("AOU_FIG_DIR", "~/Library/CloudStorage/Box-Box/Fall 2026/slide_panels_1kg_eur")))   # data and outputs live there, not in git (README.md)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(readr)
})

FONT <- "sans"

BASE <- 7.5
GLITCH_BAND <- c(0.02, 0.05)
SHOW_BAND <- FALSE   # shaded 0.02-0.05 band, removed on request (as for UKB)
POINT_COL <- "grey20"
CLASS_COL <- c(FS = "#f4c40f", HS = "#fe9b00")
FIT_COL <- "slategrey"
LINE_ALPHA <- 0.65
SE_COL <- "grey55"
XLIM <- c(-0.03, 0.62)

theme_paper <- function(base_size = BASE) {
  theme_minimal(base_size = base_size, base_family = FONT) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          panel.border = element_rect(fill = NA, colour = "grey45", linewidth = 0.4),
          axis.ticks = element_line(colour = "grey45", linewidth = 0.3),
          axis.ticks.length = unit(2, "pt"),
          axis.text = element_text(colour = "grey25", size = rel(0.9)),
          axis.title = element_text(colour = "grey10"),
          plot.title = element_text(size = rel(1.0), colour = "grey10", margin = margin(b = 3)),
          plot.title.position = "panel",
          plot.tag = element_text(face = "bold", size = rel(1.25)),
          plot.margin = margin(4, 6, 4, 4))
}
theme_set(theme_paper())

lab_x <- "marker genetic relatedness, x"
lab_y <- "phenotypic covariance"   # mean cross-product of standardised residuals per bin, as for UKB

TABLES <- "tables"
FITS <- c("FS")   # class fits drawn (HS and OneSlopeOffsets removed, matching the UKB figures)
FROM_DATA <- !file.exists(file.path(TABLES, "panel_params.csv"))   # off the Workbench: the exported paper_figure_data/
if (FROM_DATA) {
  D_TR <- read_csv("paper_figure_data/aou_traits.csv", show_col_types = FALSE)
  D_PTS <- read_csv("paper_figure_data/aou_points.csv", show_col_types = FALSE)
  D_FITS <- read_csv("paper_figure_data/aou_fits.csv", show_col_types = FALSE)
  params <- transmute(D_TR, phenotype, h2_unrel)
} else params <- read_csv(file.path(TABLES, "panel_params.csv"), show_col_types = FALSE)

# file stem -> trait name, and the groups of the All of Us supplementary slides
NAMES <- c(
  Standing_height = "Standing height", weight = "Weight", Body_mass_index_BMI = "Body mass index (BMI)",
  Waist_circumference = "Waist circumference", hip_circumference = "Hip circumference",
  waist_hip_ratio = "Waist-to-hip ratio", total_cholesterol = "Total cholesterol",
  hdl_cholesterol = "HDL cholesterol", ldl_cholesterol = "LDL cholesterol", triglycerides = "Triglycerides",
  glucose = "Glucose", hba1c = "Glycated haemoglobin (HbA1c)", wbc_count = "White blood cell count",
  neutrophil_count = "Neutrophil count", lymphocyte_count = "Lymphocyte count",
  monocyte_count = "Monocyte count", eosinophil_count = "Eosinophil count", basophil_count = "Basophil count",
  rbc_count = "Red blood cell count", hemoglobin = "Haemoglobin", hematocrit = "Haematocrit",
  mcv = "Mean corpuscular volume (MCV)", mch = "Mean corpuscular haemoglobin (MCH)",
  mchc = "Mean corpuscular haemoglobin concentration (MCHC)", platelet_count = "Platelet count",
  alt = "Alanine aminotransferase (ALT)", creatinine = "Creatinine", systolic_bp = "Systolic blood pressure",
  diastolic_bp = "Diastolic blood pressure", heart_rate = "Heart rate",
  Alcohol_use_AUDIT_C = "Alcohol use (AUDIT-C)", cigarettes_per_day = "Cigarettes per day",
  pss_score = "Perceived stress (PSS)", loneliness_score = "Loneliness score",
  social_support_score = "Social support score", eds_score = "Everyday discrimination (EDS)")
GROUPS <- list(
  "Anthropometry" = c("Standing_height", "weight", "Body_mass_index_BMI", "Waist_circumference",
                      "hip_circumference", "waist_hip_ratio"),
  "Lipids and glucose" = c("total_cholesterol", "hdl_cholesterol", "ldl_cholesterol", "triglycerides",
                           "glucose", "hba1c"),
  "White blood cells" = c("wbc_count", "neutrophil_count", "lymphocyte_count", "monocyte_count",
                          "eosinophil_count", "basophil_count"),
  "Red blood cells" = c("rbc_count", "hemoglobin", "hematocrit", "mcv", "mch", "mchc"),
  "Platelets, liver, kidney and cardiovascular" = c("platelet_count", "alt", "creatinine", "systolic_bp",
                                                    "diastolic_bp", "heart_rate"),
  "Lifestyle and psychosocial" = c("Alcohol_use_AUDIT_C", "cigarettes_per_day", "pss_score",
                                   "loneliness_score", "social_support_score", "eds_score"))
stopifnot(setequal(unlist(GROUPS), names(NAMES)))

# panel_params.csv is keyed by phenotype; the four slide traits have other file stems
STEM_PHENO <- c(Standing_height = "height", Body_mass_index_BMI = "bmi",
                Waist_circumference = "waist_circumference", Alcohol_use_AUDIT_C = "alcohol_audit_c_score")
pheno_of <- function(stem) if (stem %in% names(STEM_PHENO)) STEM_PHENO[[stem]] else stem

panel <- function(stem, title) {
  if (FROM_DATA) {
    tr <- D_TR$trait[D_TR$stem == stem]
    pts <- filter(D_PTS, trait == tr) |>
      mutate(group = ifelse(pairs == "parent_offspring", "parent_offspring", "binned"),
             x = x + ifelse(group == "parent_offspring", 0.004, 0))   # the notebook's drawing nudge (PO_XOFF)
    fits <- filter(D_FITS, trait == tr)
  } else {
    pts <- read_csv(file.path(TABLES, paste0(stem, "_points.csv")), show_col_types = FALSE)
    fits <- read_csv(file.path(TABLES, paste0(stem, "_fits.csv")), show_col_types = FALSE)
  }
  oso <- filter(fits, model == "OneSlopeOffsets")
  cls <- filter(fits, model %in% FITS)
  h2 <- params$h2_unrel[params$phenotype == pheno_of(stem)]
  stopifnot(length(h2) == 1)
  binned <- filter(pts, group == "binned"); po <- filter(pts, group == "parent_offspring")
  # y range from the points and the drawn fits, as for UKB -- not from the error bars
  yr <- range(c(pts$y, cls$y))

  p <- ggplot() +
    (if (SHOW_BAND) annotate("rect", xmin = GLITCH_BAND[1], xmax = GLITCH_BAND[2], ymin = -Inf, ymax = Inf,
             fill = "#4C78A8", alpha = 0.10)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3)
  if (is.finite(h2))
    p <- p + geom_abline(slope = h2, intercept = 0, colour = "grey35", linetype = "22", linewidth = 0.45)
  p <- p +
    # (the one-slope-plus-offsets and half-sib fits are no longer drawn, as for UKB)
    geom_line(data = cls, aes(x, y, group = segment), colour = CLASS_COL[cls$model], linewidth = 0.6,
              alpha = LINE_ALPHA) +
    geom_linerange(data = pts, aes(x, ymin = y - se, ymax = y + se), colour = SE_COL, linewidth = 0.25,
                   alpha = 0.7, na.rm = TRUE) +
    geom_point(data = binned, aes(x, y), colour = POINT_COL, size = 0.75, stroke = 0, alpha = 0.9) +
    geom_point(data = po, aes(x, y), colour = POINT_COL, shape = 17, size = 1.0, stroke = 0, alpha = 0.9) +
    coord_cartesian(xlim = XLIM, ylim = yr, expand = TRUE) +
    scale_x_continuous(breaks = c(0, 0.2, 0.4, 0.6)) +
    scale_y_continuous(n.breaks = 4) +
    labs(title = title, x = lab_x, y = lab_y)
  if (is.finite(h2))
    p <- p + annotate("text", x = XLIM[1] + 0.01, y = Inf, vjust = 1.6, hjust = 0, family = FONT,
                      size = BASE * 0.8 / .pt, colour = "grey30",
                      label = sprintf("hat(h)[Unrel]^2 == '%s'", sub("^-(0\\.00)$", "\\1", sprintf("%.2f", h2))),
                      parse = TRUE)
  p
}

supp_title <- function(t) {
  if (!grepl("^[A-Z]{2}", t)) t <- paste0(tolower(substr(t, 1, 1)), substr(t, 2, nchar(t)))
  paste(strwrap(t, width = 30), collapse = "\n")
}

# a key in the first free slot, since these panels encode more than the UKB ones
key_panel <- function() {
  items <- list(
    list(type = "pt", lab = "binned mean, ±1 SE"),
    list(type = "po", lab = "parent–offspring"),
    list(type = "cls", col = CLASS_COL[["FS"]], lab = "FS fit (0.4-0.6)"),
    list(type = "h2", lab = "slope*' = '*hat(h)[Unrel]^2"))
  n <- length(items); ys <- rev(seq_len(n))
  p <- ggplot() + xlim(0, 1) + ylim(0.3, n + 0.7) + theme_void(base_family = FONT)
  for (k in seq_len(n)) {
    it <- items[[k]]; y <- ys[k]
    p <- p + switch(it$type,
      pt  = list(annotate("segment", x = 0.06, xend = 0.06, y = y - 0.28, yend = y + 0.28, colour = SE_COL,
                          linewidth = 0.35), annotate("point", x = 0.06, y = y, colour = POINT_COL, size = 1.6)),
      po  = annotate("point", x = 0.06, y = y, colour = POINT_COL, shape = 17, size = 1.9),
      fit = annotate("segment", x = 0.0, xend = 0.12, y = y, yend = y, colour = FIT_COL, linewidth = 0.6,
                     alpha = LINE_ALPHA),
      cls = annotate("segment", x = 0.0, xend = 0.12, y = y, yend = y, colour = it$col, linewidth = 0.7,
                     alpha = LINE_ALPHA),
      h2  = annotate("segment", x = 0.0, xend = 0.12, y = y, yend = y, colour = "grey35", linetype = "22",
                     linewidth = 0.5))
    p <- p + annotate("text", x = 0.17, y = y, label = it$lab, parse = it$type == "h2", hjust = 0,
                      family = FONT, size = BASE * 0.9 / .pt, colour = "grey15")
  }
  p
}

save_fig <- function(p, file, w, h) {
  ggsave(paste0(file, ".pdf"), p, width = w, height = h, device = cairo_pdf)
  ggsave(paste0(file, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
}

dir.create("paper_figures", showWarnings = FALSE)
index <- list()
for (g in names(GROUPS)) {
  stems <- GROUPS[[g]]
  stems <- stems[order(tolower(NAMES[stems]))]          # alphabetical, as in the UKB supplement
  ps <- lapply(stems, function(s) panel(s, supp_title(NAMES[[s]])))
  ncol <- 4; nrow <- ceiling((length(ps) + 1) / ncol)
  # The key goes in the first free slot as an inset on an empty cell: as a grid
  # panel of its own it stops patchwork collecting the y titles into one. Its
  # tag (the letter after the last panel) is hidden.
  key <- key_panel() + theme(plot.tag = element_blank())
  fig <- (wrap_plots(c(ps, list(plot_spacer())), ncol = ncol) +
            inset_element(key, 0, 0, 1, 1, align_to = "full")) + plot_layout(axis_titles = "collect") +
    plot_annotation(tag_levels = "a", caption = lab_x,
                    theme = theme(plot.caption = element_text(family = FONT, size = BASE, hjust = 0.5))) &
    theme(plot.title = element_text(size = BASE * 0.92, lineheight = 0.95), axis.title.y = element_text(size = BASE),
          axis.title.x = element_blank())
  stem <- paste0("paper_figures/figS_empirical_aou_", gsub("[^a-z]+", "_", tolower(g)))
  save_fig(fig, stem, 7.08, 0.4 + 1.72 * nrow)
  index[[g]] <- data.frame(group = g, file = basename(stem), panel = letters[seq_along(stems)],
                           trait = unname(NAMES[stems]), stem = stems)
  cat("wrote", stem, "\n")
}
write.csv(do.call(rbind, index), "paper_figures/supplementary_panels_aou.csv", row.names = FALSE)
cat("done\n")
