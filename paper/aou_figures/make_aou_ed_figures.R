# Extended Data figures for the nat version (figED_empirical_aou_{1,2}), from paper_figure_data/, in the
# style of the UK Biobank ones (~/Desktop/ukb/publication/nat_common.R, make_nat_ed_figures.R): Helvetica,
# 180 mm wide, one row per trait group with a shared y axis, its letter and name in a strip on the left,
# axis titles with rules, colour by theme as in the UKB figures (blue anthropometry, pink biomarkers,
# green lifestyle). Bin means as open circles. Kept for All of Us: +/-1 SE jackknife bars (clipped at the panel), parent-offspring
# triangles (in no fit), the dashed slope is h2_Unrel. LOESS (span 0.5) on the bin means except
# parent-offspring, weighted by 1/SE^2, not drawn across stretches with no bin within 0.1; LOESS and
# full-sibling fit behind the points.
#   Rscript make_aou_ed_figures.R     (writes, under $AOU_FIG_DIR, paper_figures/figED_empirical_aou_{1,2})

invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
setwd(path.expand(Sys.getenv("AOU_FIG_DIR", "~/Library/CloudStorage/Box-Box/Fall 2026/slide_panels_1kg_eur")))   # data and outputs live there, not in git (README.md)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(dplyr); library(readr) })
DATA <- "paper_figure_data"; OUT <- "paper_figures"

FONT <- "Helvetica"; BASE <- 6.5; W <- 180 / 25.4; ROW_IN <- 1.12; NCOL <- 6
SPAN <- 0.5; XLIM <- c(-0.03, 0.63); PO_SHIFT <- 0.004
LABEL_FRAC <- 0.7   # points at x < LABEL_X sit in the lower 70% of the row's y range, below the h2 label
LABEL_X <- 0.3
COL_ZERO <- "#bfbfbf"; COL_H2 <- "#737373"; COL_LOESS <- "#9e9e9e"; COL_FS <- "#e69f00"
lw <- function(pt) pt / .pt * 72.27 / 96
LW_S <- 3.6   # as the UKB ED figures (make_nat_ed_figures.R LW)

traits <- read_csv(file.path(DATA, "aou_traits.csv"), show_col_types = FALSE) |>
  mutate(trait_group = ifelse(grepl("^Platelets", trait_group), "Platelets, liver, kidney and cardiovascular", trait_group))
pts <- read_csv(file.path(DATA, "aou_points.csv"), show_col_types = FALSE) |>
  mutate(x = ifelse(pairs == "parent_offspring", x + PO_SHIFT, x))
fits <- read_csv(file.path(DATA, "aou_fits.csv"), show_col_types = FALSE) |> filter(model == "FS")

SHORT <- c("Body mass index (BMI)" = "BMI", "Hip circumference" = "Hip circumference", "Standing height" = "Height",
  "Glycated haemoglobin (HbA1c)" = "HbA1c", "White blood cell count" = "WBC count",
  "Mean corpuscular haemoglobin (MCH)" = "MCH", "Mean corpuscular haemoglobin concentration (MCHC)" = "MCHC",
  "Mean corpuscular volume (MCV)" = "MCV", "Red blood cell count" = "RBC count",
  "Alanine aminotransferase (ALT)" = "ALT", "Diastolic blood pressure" = "Diastolic BP",
  "Systolic blood pressure" = "Systolic BP", "Alcohol use (AUDIT-C)" = "Alcohol use\n(AUDIT-C)",
  "Everyday discrimination (EDS)" = "Everyday\ndiscrimination (EDS)", "Loneliness score" = "Loneliness score",
  "Perceived stress (PSS)" = "Perceived stress\n(PSS)", "Social support score" = "Social support\nscore")
short <- function(t) if (t %in% names(SHORT)) SHORT[[t]] else t

BLUE <- c("#0072b2", "#7fbfe8"); PINK <- c("#cc79a7", "#f2bfdd"); GREEN <- c("#009e73", "#80d9be")
R <- function(g, name, col) list(g = g, name = name, dark = col[1], light = col[2])
FIGS <- list(   # 1: anthropometry and lifestyle; 2: blood biomarkers and clinical measures
  list(R("Anthropometry", "Anthropometry", BLUE), R("Lifestyle and psychosocial", "Lifestyle and\npsychosocial", GREEN)),
  list(R("Lipids and glucose", "Lipids and\nglucose", PINK), R("White blood cells", "White blood\ncells", PINK),
       R("Red blood cells", "Red blood\ncells", PINK),
       R("Platelets, liver, kidney and cardiovascular", "Platelets, liver,\nkidney, cardio.", PINK)))

theme_set(theme_classic(base_size = BASE, base_family = FONT) +
  theme(axis.line = element_line(linewidth = lw(0.5)), axis.ticks = element_line(linewidth = lw(0.5)),
        axis.ticks.length = unit(1.5, "pt"), axis.text = element_text(size = BASE * 0.95, colour = "black"),
        plot.title = element_text(face = "bold", size = BASE, lineheight = 0.95, margin = margin(b = 2)),
        plot.margin = margin(3, 4, 2, 3)))

trait_data <- function(tr) {
  p <- filter(pts, trait == tr); b <- filter(p, pairs == "all_except_parent_offspring")
  lo <- loess(y ~ x, data = b, span = SPAN, weights = 1 / b$se^2)
  lg <- tibble(x = seq(min(b$x), max(b$x), length.out = 200)); lg$y <- predict(lo, lg)
  lg$y[sapply(lg$x, function(v) min(abs(b$x - v))) > 0.1] <- NA
  list(p = p, b = b, po = filter(p, pairs == "parent_offspring"), lg = lg, fs = filter(fits, trait == tr),
       h2 = traits$h2_unrel[traits$trait == tr])
}

# one y range per row from the points and lines (not the error bars), with headroom for the h2 label
row_ylim <- function(D) {
  y <- unlist(lapply(D, function(d) c(d$p$y, d$lg$y, d$fs$y))); y <- y[!is.na(y)]
  left <- unlist(lapply(D, function(d) d$p$y[d$p$x < LABEL_X]))
  lo <- min(y, 0); hi <- max(y)
  top <- max(hi + 0.05 * (hi - lo), lo + (max(left, 0) - lo) / LABEL_FRAC)
  c(lo - 0.04 * (top - lo), top)
}

panel <- function(tr, d, row, ylim) {
  ggplot() +
    geom_hline(yintercept = 0, colour = COL_ZERO, linewidth = lw(0.4)) +
    geom_linerange(data = d$p, aes(x, ymin = y - se, ymax = y + se), colour = row$light, linewidth = lw(0.6)) +
    geom_point(data = d$b, aes(x, y), shape = 21, fill = "white", colour = row$dark, size = 0.85, stroke = 0.3) +
    geom_point(data = d$po, aes(x, y), shape = 17, colour = row$dark, size = 1.2, stroke = 0) +
    # fit lines over the points, as in the UKB ED figures
    geom_abline(slope = d$h2, intercept = 0, colour = COL_H2, linetype = "22", linewidth = lw(0.6 * LW_S)) +
    geom_line(data = d$lg, aes(x, y), na.rm = TRUE, colour = COL_LOESS, linewidth = lw(0.45 * LW_S)) +
    geom_line(data = d$fs, aes(x, y, group = segment), colour = COL_FS, linewidth = lw(0.7 * LW_S)) +
    annotate("text", x = -0.01, y = ylim[2] - 0.02 * diff(ylim), hjust = 0, vjust = 1, parse = TRUE,
             family = FONT, size = BASE * 0.8 / .pt, colour = "grey25",
             label = sprintf("hat(h)[Unrel]^2 == '%s'", sub("^-(0\\.00)$", "\\1", sprintf("%.2f", d$h2)))) +
    coord_cartesian(xlim = XLIM, ylim = ylim, expand = FALSE) +
    scale_x_continuous(breaks = c(0, 0.2, 0.4, 0.6)) + scale_y_continuous(n.breaks = 4) +
    labs(title = short(tr), x = NULL, y = NULL)
}

axis_title <- function(label, vertical, parse = FALSE) {
  tg <- grid::textGrob(if (parse) parse(text = label) else label, rot = if (vertical) 90 else 0,
                       gp = grid::gpar(fontfamily = FONT, fontsize = BASE + 2))
  half <- 0.5 * (if (vertical) grid::grobHeight(tg) else grid::grobWidth(tg)) + unit(5, "pt")
  a <- unit(0.02, "npc"); b <- unit(0.98, "npc"); m <- unit(0.5, "npc")
  gp <- grid::gpar(col = "grey45", lwd = 1.2)
  segs <- if (vertical) grid::gList(grid::segmentsGrob(m, a, m, m - half, gp = gp), grid::segmentsGrob(m, m + half, m, b, gp = gp))
          else grid::gList(grid::segmentsGrob(a, m, m - half, m, gp = gp), grid::segmentsGrob(m + half, m, b, m, gp = gp))
  wrap_elements(full = grid::grobTree(segs, tg))
}
row_strip <- function(letter, name, col) wrap_elements(clip = FALSE, full = grid::grobTree(
  grid::textGrob(letter, y = unit(1, "npc") - unit(7, "pt"), gp = grid::gpar(fontfamily = FONT, fontsize = BASE + 2.5, fontface = "bold")),
  grid::textGrob(name, rot = 90, y = 0.47, gp = grid::gpar(fontfamily = FONT, fontsize = BASE + 0.5, fontface = "italic",
                                                           col = col, lineheight = 1.05))))

key <- function() {
  sz <- BASE * 0.9 / .pt
  ggplot() +
    annotate("segment", x = 0.05, xend = 0.05, y = -0.6, yend = 0.6, colour = "grey70", linewidth = lw(0.6)) +
    annotate("point", x = 0.05, y = 0, shape = 21, fill = "white", colour = "grey30", size = 0.95, stroke = 0.3) +
    annotate("point", x = 1.45, y = 0, shape = 17, colour = "grey30", size = 1.3, stroke = 0) +
    annotate("segment", x = c(2.75, 4.2, 5.75), xend = c(2.97, 4.42, 5.97), y = 0, yend = 0,
             colour = c(COL_H2, COL_LOESS, COL_FS), linetype = c("22", "solid", "solid"),
             linewidth = lw(c(0.7, 0.45, 0.7) * LW_S)) +
    annotate("text", x = c(0.15, 1.55, 3.05, 4.5, 6.05), y = 0, hjust = 0, parse = TRUE, family = FONT, size = sz,
             label = c("'Binned mean, ±1 SE'", "'Parent–offspring'", "Slope == hat(h)[Unrel]^2",
                       sprintf("'LOESS (span %.1f)'", SPAN), "'Full-sibling fit'")) +
    coord_cartesian(xlim = c(-0.6, 7.3), ylim = c(-1, 1), expand = FALSE) + theme_void()
}

for (i in seq_along(FIGS)) {
  rows <- FIGS[[i]]; nr <- length(rows); plots <- list(); areas <- list()
  for (k in seq_len(nr)) {
    rw <- rows[[k]]; trs <- traits$trait[traits$trait_group == rw$g]; stopifnot(length(trs) == NCOL)
    D <- lapply(trs, trait_data); yl <- row_ylim(D)
    for (j in seq_along(trs)) {
      p <- panel(trs[j], D[[j]], rw, yl)
      if (j > 1) p <- p + theme(axis.text.y = element_blank())
      plots <- c(plots, list(p)); areas <- c(areas, list(area(k, j + 2)))
    }
    plots <- c(plots, list(row_strip(letters[k], rw$name, rw$dark))); areas <- c(areas, list(area(k, 1)))
  }
  fig <- wrap_plots(c(list(axis_title("Phenotypic covariance", TRUE)), plots,
                      list(axis_title("'Marker genetic relatedness, '*italic(x)", FALSE, parse = TRUE), key())),
                    design = do.call(c, c(list(area(1, 2, nr, 2)), areas,
                                          list(area(nr + 1, 3, nr + 1, NCOL + 2), area(nr + 2, 3, nr + 2, NCOL + 2)))),
                    widths = c(0.12, 0.07, 1.06, rep(1, NCOL - 1)), heights = c(rep(1, nr), 0.08, 0.15))
  H <- nr * ROW_IN + 0.56
  stem <- file.path(OUT, sprintf("figED_empirical_aou_%d", i))
  ggsave(paste0(stem, ".pdf"), fig, width = W, height = H, device = cairo_pdf)
  ggsave(paste0(stem, ".png"), fig, width = W, height = H, dpi = 300, bg = "white")
}
cat("done\n")
