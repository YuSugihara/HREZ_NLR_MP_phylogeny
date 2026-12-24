#!/usr/bin/env Rscript
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: 10_plot_hrez_tm2_branches.R <results_dir> <output_prefix>", call. = FALSE)
}

results_dir   <- args[1]
output_prefix <- args[2]

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(patchwork)
  library(svglite)
})

load_verified_tree <- function(nwk_path, tsv_path) {
  tr <- ape::read.tree(nwk_path)
  tr_lad <- ape::ladderize(tr, right = FALSE)
  diff_len <- max(abs(sort(tr_lad$edge.length) - sort(tr$edge.length)))
  stopifnot(diff_len < 1e-12)

  ann <- read.delim(tsv_path, sep = "\t", stringsAsFactors = FALSE, quote = "", fileEncoding = "UTF-8")
  stopifnot(setequal(tr_lad$tip.label, ann$tip_id))
  ann <- ann[match(tr_lad$tip.label, ann$tip_id), ]
  stopifnot(identical(tr_lad$tip.label, ann$tip_id))

  ann$expr_refseq <- ifelse(
    ann$category == "refseq",
    paste0('italic("', ann$species_abbrev, '")~"', ann$accession, '"'),
    NA_character_
  )
  list(tree = tr_lad, ann = ann)
}

build_panel <- function(dat, panel_title) {
  tr <- dat$tree
  ann <- dat$ann

  p <- ggtree(tr, ladderize = FALSE, color = "#4A5568", linewidth = 0.48) %<+% ann
  p$data$sup_num <- suppressWarnings(as.numeric(p$data$label))
  p$data$is_supported <- !p$data$isTip & !is.na(p$data$sup_num) & (p$data$sup_num >= 0.95)

  sup_lbl <- "Branch support \u2265 0.95"
  n_tips <- length(tr$tip.label)
  y_bot   <- 1.0 - 0.062 * n_tips
  y_bar   <- 1.0 - 0.032 * n_tips
  tick_h  <- 0.007 * n_tips
  lbl_off <- 0.021 * n_tips
  y_top   <- n_tips + 0.032 * n_tips
  y_lim_t <- n_tips + 0.038 * n_tips

  p <- p +
    geom_point2(
      aes(subset = is_supported, fill = sup_lbl, color = sup_lbl),
      shape = 21, size = 2.35, stroke = 0.42
    ) +
    geom_tippoint(
      aes(subset = (category == "refplant"), fill = "RefPlantNLR reference", color = "RefPlantNLR reference"),
      shape = 21, size = 2.80, stroke = 0.42
    ) +
    geom_tippoint(
      aes(subset = (category == "target"), fill = "HREZ / Tm-2\u00b2", color = "HREZ / Tm-2\u00b2"),
      shape = 21, size = 3.20, stroke = 0.48
    ) +
    geom_tiplab(
      aes(subset = (category == "refseq"), label = expr_refseq),
      parse = TRUE, offset = 0.012, size = 3.35, color = "#525E6B", family = "Helvetica"
    ) +
    geom_tiplab(
      aes(subset = (category == "refplant"), label = display_label),
      offset = 0.012, size = 3.55, fontface = "bold", color = "#111111", family = "Helvetica"
    ) +
    geom_tiplab(
      aes(subset = (category == "target"), label = display_label),
      offset = 0.012, size = 3.75, fontface = "bold", color = "#C93B2B", family = "Helvetica"
    ) +
    scale_fill_manual(
      name = NULL,
      values = setNames(
        c("#C93B2B", "#155774", "#111111"),
        c("HREZ / Tm-2\u00b2", "RefPlantNLR reference", sup_lbl)
      ),
      breaks = c("HREZ / Tm-2\u00b2", "RefPlantNLR reference", sup_lbl),
      guide = guide_legend(ncol = 3, override.aes = list(size = 3.4, shape = 21))
    ) +
    scale_color_manual(
      name = NULL,
      values = setNames(
        c("#FFFFFF", "#FFFFFF", "#FFFFFF"),
        c("HREZ / Tm-2\u00b2", "RefPlantNLR reference", sup_lbl)
      ),
      breaks = c("HREZ / Tm-2\u00b2", "RefPlantNLR reference", sup_lbl),
      guide = "none"
    ) +
    annotate("segment", x = 0.0, xend = 0.05, y = y_bar, yend = y_bar, color = "#111111", linewidth = 0.70) +
    annotate("segment", x = 0.0, xend = 0.0, y = y_bar - tick_h, yend = y_bar + tick_h, color = "#111111", linewidth = 0.70) +
    annotate("segment", x = 0.05, xend = 0.05, y = y_bar - tick_h, yend = y_bar + tick_h, color = "#111111", linewidth = 0.70) +
    annotate("text", x = 0.025, y = y_bar - lbl_off, label = "0.05", size = 3.60, color = "#111111", family = "Helvetica") +
    annotate("text", x = -0.01, y = y_top, label = panel_title, hjust = 0, vjust = 1, size = 4.65, fontface = "bold", color = "#111111", family = "Helvetica") +
    coord_cartesian(xlim = c(-0.01, 0.72), ylim = c(y_bot, y_lim_t), clip = "off") +
    theme_void(base_family = "Helvetica") +
    theme(
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      panel.background = element_rect(fill = "#FFFFFF", color = NA),
      plot.margin = margin(6, 6, 4, 6, "pt")
    )
  p
}

dat_a <- load_verified_tree(
  file.path(results_dir, "10_HREZ_branch.nwk"),
  file.path(results_dir, "10_HREZ_branch_annotations.tsv")
)
dat_b <- load_verified_tree(
  file.path(results_dir, "10_Tm2_branch.nwk"),
  file.path(results_dir, "10_Tm2_branch_annotations.tsv")
)

pa <- build_panel(dat_a, "(a)  Branches containing HREZ")
pb <- build_panel(dat_b, "(b)  Branches containing Tm-2\u00b2")

combined <- patchwork::wrap_plots(pa, pb, ncol = 2, widths = c(1, 1), guides = "collect") &
  theme(
    plot.background = element_rect(fill = "#FFFFFF", color = NA),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.background = element_rect(fill = "#FFFFFF", color = NA),
    legend.margin = margin(2, 6, 4, 6, "pt"),
    legend.text = element_text(size = 11.0, color = "#111111", family = "Helvetica"),
    legend.key.height = unit(14, "pt"),
    legend.key.width = unit(14, "pt"),
    legend.key = element_rect(fill = "#FFFFFF", color = NA)
  )

W <- 10.2
H <- 13.8

dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)

out_pdf <- paste0(output_prefix, ".pdf")
out_svg <- paste0(output_prefix, ".svg")

grDevices::cairo_pdf(out_pdf, width = W, height = H, bg = "white", family = "Helvetica")
print(combined)
invisible(dev.off())

svglite::svglite(out_svg, width = W, height = H, bg = "white")
print(combined)
invisible(dev.off())

cat("Wrote:", out_pdf, "and", out_svg, "\n")
