#!/usr/bin/env Rscript
# 24_ST_figures.R
# Figure 6A-D (4 sections x 3 panels: H&E | SpaCET class | co-localization)
# and Figure 6E-H (Epi_AIScoreH vs Macro_SPP1 scatter per section).
# Also writes per-section Spearman correlation (results/06_ST/spacor_results.csv)
# and re-saves data/processed/st_objects.qs2 with the analysis metadata
# (tumor_stroma, signature scores, co-localization class) for downstream
# COMMOT / enrichment scripts.
# Inputs : data/processed/st_objects.qs2
#          results/06_ST/spot_scores.csv
#          results/06_ST/spacet_spot_proportions.csv
# Outputs: results/06_ST/fig6A_D_spatial.pdf/.png
#          results/06_ST/fig6E_H_correlation.pdf/.png
#          results/06_ST/spacor_results.csv
#          data/processed/st_objects.qs2 (metadata added)

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(png)
})

# Resolve the shared configuration after relocation; no author-machine paths.
.root <- Sys.getenv("BCMC_PROJECT_ROOT", unset = getwd())
.sources <- c(file.path(.root, "scripts", "00_common.R"),
              file.path(.root, "code", "legacy", "00_common.R"),
              file.path(.root, "code", "legacy", "scripts", "00_common.R"))
.args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(.args)) .sources <- c(file.path(dirname(normalizePath(sub("^--file=", "", .args[1]))), "00_common.R"), .sources)
.sources <- .sources[file.exists(.sources)]
if (!length(.sources)) stop("Cannot find 00_common.R; set BCMC_PROJECT_ROOT or run from project root")
source(.sources[1], encoding = "UTF-8")
root <- PROJ
out_res <- file.path(RES, "06_ST")

objs <- qs_read(file.path(DATA, "processed", "st_objects.qs2"), nthreads = 8)
scores <- read.csv(file.path(out_res, "spot_scores.csv"), stringsAsFactors = FALSE)
spacet <- read.csv(file.path(out_res, "spacet_spot_proportions.csv"),
                   stringsAsFactors = FALSE)

sample_labels <- c(
  Wang_P1 = "Wang et al. P1",
  Wang_P2 = "Wang et al. P2",
  GSE225857_P1 = "GSE225857 P1",
  GSE225857_P3 = "GSE225857 P3"
)
sample_order <- names(sample_labels)

# panel colours follow the published Fig. 6A-D (tumour yellow, stroma grey,
# border/interface black); co-localization colours follow the task spec
class_cols <- c(Tumor = "#FFC400", Stroma = "#C8C8C8", Border = "#1A1A1A")
coloc_levels <- c("Both", "Epi only", "Macro only", "Other")
coloc_cols <- c(Both = "#762A83", `Epi only` = "#D73027",
                `Macro only` = "#4575B4", Other = "#BDBDBD")

# ---- merge metadata into objects and classify co-localization -------------
meta_all <- list()
for (nm in sample_order) {
  obj <- objs[[nm]]
  ss <- scores[scores$sample == nm, ]
  stopifnot(nrow(ss) == ncol(obj), setequal(ss$barcode, colnames(obj)))
  ss <- ss[match(colnames(obj), ss$barcode), ]
  sp <- spacet[spacet$sample == nm, ]
  sp <- sp[match(colnames(obj), sp$barcode), ]

  hi_e <- ss$Epi_AIScoreH > median(ss$Epi_AIScoreH)
  hi_m <- ss$Macro_SPP1 > median(ss$Macro_SPP1)
  coloc <- ifelse(hi_e & hi_m, "Both",
                  ifelse(hi_e, "Epi only",
                         ifelse(hi_m, "Macro only", "Other")))
  coloc <- factor(coloc, levels = coloc_levels)

  obj$Epi_AIScoreH <- ss$Epi_AIScoreH
  obj$Macro_SPP1 <- ss$Macro_SPP1
  obj$tumor_stroma <- factor(sp$tumor_stroma, levels = c("Tumor", "Stroma", "Border"))
  obj$coloc_class <- coloc
  obj$malignant_prop <- sp$malignant_prop
  obj$stromal_prop <- sp$stromal_prop
  objs[[nm]] <- obj

  meta_all[[nm]] <- data.frame(
    sample = nm,
    barcode = colnames(obj),
    tumor_stroma = as.character(obj$tumor_stroma),
    Epi_AIScoreH = ss$Epi_AIScoreH,
    Macro_SPP1 = ss$Macro_SPP1,
    coloc_class = as.character(coloc),
    stringsAsFactors = FALSE
  )
  message(sprintf("%s: Both %d / Epi only %d / Macro only %d / Other %d",
                  nm, sum(coloc == "Both"), sum(coloc == "Epi only"),
                  sum(coloc == "Macro only"), sum(coloc == "Other")))
}

# ---- helpers -------------------------------------------------------------
spot_df <- function(obj) {
  coords <- GetTissueCoordinates(obj, scale = NULL)
  sf <- obj@images[[1]]@scale.factors$lowres
  df <- data.frame(x = coords[colnames(obj), "x"] * sf,
                   y = -coords[colnames(obj), "y"] * sf,
                   row.names = colnames(obj))
  stopifnot(nrow(df) == ncol(obj))  # every QC-passing spot is plotted
  df
}

spatial_base <- function(obj, df, show_image = FALSE) {
  rast <- obj@images[[1]]@image
  h <- nrow(rast); w <- ncol(rast)
  xr <- range(df$x); yr <- range(df$y)
  pad <- 0.05 * max(diff(xr), diff(yr))
  p <- ggplot()
  if (show_image) {
    p <- p + annotation_custom(
      grob = rasterGrob(rast, interpolate = TRUE),
      xmin = 0, xmax = w, ymin = -h, ymax = 0
    )
  }
  p + coord_fixed(xlim = c(xr[1] - pad, xr[2] + pad),
                  ylim = c(yr[1] - pad, yr[2] + pad), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(2, 2, 2, 2),
          panel.background = element_rect(fill = "#EBEBEB", colour = NA))
}

p_he <- function(obj) {
  df <- spot_df(obj)
  spatial_base(obj, df, show_image = TRUE) +
    geom_point(data = df, aes(x, y), size = 0.18, colour = "white", alpha = 0.18)
}

p_class <- function(obj) {
  df <- spot_df(obj)
  df$cls <- obj$tumor_stroma
  spatial_base(obj, df) +
    geom_point(data = df, aes(x, y, colour = cls), size = 0.7) +
    scale_colour_manual(values = class_cols, drop = FALSE, name = "SpaCET class") +
    guides(colour = guide_legend(override.aes = list(size = 3)))
}

p_coloc <- function(obj) {
  df <- spot_df(obj)
  df$cls <- obj$coloc_class
  spatial_base(obj, df) +
    geom_point(data = df, aes(x, y, colour = cls), size = 0.7) +
    scale_colour_manual(values = coloc_cols, drop = FALSE, name = "Co-localization") +
    guides(colour = guide_legend(override.aes = list(size = 3), ncol = 2))
}

p_rowlabel <- function(label) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = label, angle = 90,
             size = 4.2, fontface = "bold", lineheight = 1.1) +
    coord_cartesian(clip = "off") + theme_void()
}

# ---- Figure 6A-D ---------------------------------------------------------
rows <- lapply(sample_order, function(nm) {
  obj <- objs[[nm]]
  (p_rowlabel(sample_labels[[nm]]) | p_he(obj) | p_class(obj) | p_coloc(obj)) +
    plot_layout(widths = c(0.10, 1, 1, 1))
})

fig_ad <- wrap_plots(rows, ncol = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Spatial co-localization of Epi_AIScoreH and Macro_SPP1",
    theme = theme(plot.title = element_text(size = 14, face = "bold",
                                            hjust = 0.5))
  ) &
  theme(legend.position = "bottom", legend.text = element_text(size = 9),
        legend.title = element_text(size = 10, face = "bold"))

ggsave(file.path(out_res, "fig6A_D_spatial.pdf"), fig_ad,
       width = 12, height = 15, units = "in", device = cairo_pdf)
ggsave(file.path(out_res, "fig6A_D_spatial.png"), fig_ad,
       width = 12, height = 15, units = "in", dpi = 300)

# ---- Figure 6E-H + Spearman ---------------------------------------------
cor_rows <- list()
scatter_plots <- list()
for (nm in sample_order) {
  obj <- objs[[nm]]
  df <- data.frame(Epi = obj$Epi_AIScoreH, Macro = obj$Macro_SPP1,
                   cls = obj$tumor_stroma)
  ct <- cor.test(df$Epi, df$Macro, method = "spearman", exact = FALSE)
  cor_rows[[nm]] <- data.frame(
    sample = nm, n_spots = nrow(df),
    spearman_R = unname(ct$estimate), p_value = ct$p.value,
    method = "Descriptive Spearman at spot level; naive P ignores spatial dependence; not patient-level evidence",
    stringsAsFactors = FALSE
  )
  lab <- sprintf("R = %.2f, naive P %s", ct$estimate,
                 ifelse(ct$p.value < 2.2e-16, "< 2.2e-16",
                        paste0("= ", format(ct$p.value, digits = 3))))
  scatter_plots[[nm]] <- ggplot(df, aes(Epi, Macro)) +
    geom_point(colour = "#3B6FB6", size = 0.7, alpha = 0.55) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                colour = "#F5A623", linewidth = 0.7) +
    annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.08, vjust = 1.3,
             size = 3.6) +
    labs(x = "Epi_AIScoreH", y = "Macro_SPP1",
         title = sample_labels[[nm]]) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5))
}

spacor <- do.call(rbind, cor_rows)
spacor$naive_FDR_across_sections <- p.adjust(spacor$p_value, method = "BH")
spacor$spatial_dependence_adjusted <- FALSE
write.csv(spacor, file.path(out_res, "spacor_results.csv"), row.names = FALSE)
print(spacor)

fig_eh <- wrap_plots(scatter_plots, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Epi_AIScoreH vs Macro_SPP1 correlation per section",
    theme = theme(plot.title = element_text(size = 12, face = "bold",
                                            hjust = 0.5))
  ) &
  theme(legend.position = "bottom")

ggsave(file.path(out_res, "fig6E_H_correlation.pdf"), fig_eh,
       width = 8.5, height = 8, units = "in", device = cairo_pdf)
ggsave(file.path(out_res, "fig6E_H_correlation.png"), fig_eh,
       width = 8.5, height = 8, units = "in", dpi = 300)

# ---- re-save objects with analysis metadata ------------------------------
qs_save(objs, file.path(DATA, "processed", "st_objects.qs2"), nthreads = 8)
cat("Re-saved st_objects.qs2 with tumor_stroma / signature / coloc metadata\n")

write.csv(do.call(rbind, meta_all), file.path(out_res, "spot_metadata_final.csv"),
          row.names = FALSE)
cat("Done.\n")
