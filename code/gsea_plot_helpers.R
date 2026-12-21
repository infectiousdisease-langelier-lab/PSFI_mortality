# Helpers for the polished Reactome GSEA bar plots (Fig 1B, Fig 5C, Fig 5D, Supp Fig 4).
# Sourced by mortality_analysis.Rmd, EARLI_data.Rmd and public_data.Rmd, after cohort_setup.R (BORDER_LINEWIDTH is defined there)
# and with the tidyverse loaded (dplyr, ggplot2).

gsea_pathway_labels <- c(
  "REACTOME_NEUTROPHIL_DEGRANULATION"                              = "Neutrophil degranulation",
  "REACTOME_INTERLEUKIN_4_AND_INTERLEUKIN_13_SIGNALING"            = "IL4 and IL13 signaling",
  "REACTOME_TOLL_LIKE_RECEPTOR_TLR1_TLR2_CASCADE"                  = "TLR1:TLR2 cascade",
  "REACTOME_COMPLEMENT_CASCADE"                                    = "Complement cascade",
  "REACTOME_CLASS_I_MHC_MEDIATED_ANTIGEN_PROCESSING_PRESENTATION"  = "MHC I antigen presentation",
  "REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR"                  = "Signaling by BCR",
  "REACTOME_TCR_SIGNALING"                                         = "TCR signaling",
  "REACTOME_INTERFERON_GAMMA_SIGNALING"                            = "IFN-\u03b3 signaling",
  "REACTOME_INTERFERON_ALPHA_BETA_SIGNALING"                       = "IFN-\u03b1/\u03b2 signaling"
)

## Theme of the GSEA bar plots: Arial, text size ts (17 pt for the stand-alone panel, 12 pt for the complete figures).
gsea_clean_theme_fn <- function(ts = 17) theme(
  plot.title = element_text(hjust = 0.5, size = ts, face = "plain"),
  axis.text = element_text(size = ts, color = "black"),
  text = element_text(size = ts, family = "Arial"),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  plot.margin = unit(c(0.3, 0.2, 0.7, 0), "cm")
)

## ---- Hand-drawn legend swatches ----
make_legend_grob <- function(rows, keywidth_cm, keyheight_cm, row_gap_cm = 0.5,
                              text_size = 17, font = "Arial", vp_width_cm = 5.5, center_text = NULL, center_lines = NULL) {
  n <- length(rows)
  line_height_cm <- text_size / 72 * 2.54 * 1.05
  row_heights_cm <- vapply(rows, function(r) {
    n_lines <- if (is.character(r$label)) length(strsplit(r$label, "\n")[[1]]) else 1  # expression labels: one line
    max(keyheight_cm, n_lines * line_height_cm)
  }, numeric(1))
  total_height_cm <- sum(row_heights_cm) + row_gap_cm * (n - 1)
  y_tops_cm <- total_height_cm - c(0, cumsum(row_heights_cm + row_gap_cm)[-n])
  y_centers_cm <- y_tops_cm - row_heights_cm / 2

  grobs <- list()
  for (i in seq_len(n)) {
    r <- rows[[i]]
    grobs[[length(grobs) + 1]] <- grid::rectGrob(
      x = unit(keywidth_cm / 2, "cm"), y = unit(y_centers_cm[i], "cm"),
      width = unit(keywidth_cm, "cm"), height = unit(keyheight_cm, "cm"),
      gp = grid::gpar(
        fill = r$fill,
        col = if (is.null(r$border)) NA else r$border,
        lwd = if (is.null(r$border)) 0 else 1
      )
    )
    grobs[[length(grobs) + 1]] <- grid::textGrob(
      r$label, x = unit(keywidth_cm + 0.15, "cm"), y = unit(y_centers_cm[i], "cm"),
      just = c("left", "center"),
      gp = grid::gpar(fontsize = text_size, fontfamily = font, lineheight = 0.95)
    )
  }
  if (!is.null(center_text)) {   # one label centred between the rows (used for the two hollow boxes of Fig 1B)
    grobs[[length(grobs) + 1]] <- grid::textGrob(
      center_text, x = unit(keywidth_cm + 0.15, "cm"), y = unit(mean(y_centers_cm), "cm"),
      just = c("left", "center"),
      gp = grid::gpar(fontsize = text_size, fontfamily = font, lineheight = 0.95)
    )
  }
  if (!is.null(center_lines)) {   # a tight block of lines centred between the rows (Banerjee: "Not significant" / "(Padj > 0.05)")
    m <- length(center_lines)
    for (k in seq_len(m)) {
      grobs[[length(grobs) + 1]] <- grid::textGrob(
        center_lines[[k]], x = unit(keywidth_cm + 0.15, "cm"),
        y = unit(mean(y_centers_cm) + ((m + 1) / 2 - k) * line_height_cm * 1.3, "cm"),
        just = c("left", "center"),
        gp = grid::gpar(fontsize = text_size, fontfamily = font)
      )
    }
  }
  grid::gTree(
    children = do.call(grid::gList, grobs),
    vp = grid::viewport(width = unit(vp_width_cm, "cm"), height = unit(total_height_cm, "cm"))
  )
}


# text_size = 17 is the stand-alone panel (8 x 5 in); text_size = 12 gives the same panel at the
# 12 pt used by the other panels of the complete figures (scaled to about 5.7 x 3.5 in).
# up_label / down_label are the legend texts for the red and blue filled bars (default: mortality vs
# survival; the Banerjee et al. plot compares complicated vs uncomplicated course instead).
plot_gsea_clean <- function(gsea_res, cohort_title, text_size = 17,
                            up_label = "Upregulated\nwith mortality",
                            down_label = "Upregulated\nwith survival",
                            x_breaks = NULL, blue_hollow_label = expression("(P"[adj] ~ "> 0.05)"),
                            legend_rel_width = 1.6, hollow_block = FALSE) {
  # legend_rel_width: width of the legend column relative to the plot (4); widen it for long legend texts
  # x_breaks: x-axis tick positions (default: -3:3 at 17 pt, -2/0/2 at smaller sizes)
  # blue_hollow_label: text next to the hollow blue legend box ("" = box without text)
  sc <- text_size / 17
  legend_vp_cm <- if (legend_rel_width > 1.6) 6.8 * sc else 5.5 * sc
  df_to_plot_clean <- gsea_res %>%
    filter(pathway %in% names(gsea_pathway_labels)) %>%
    mutate(
      pathway_label = gsea_pathway_labels[pathway],
      # these category names are also used for the Banerjee plot (up = positive NES, down = negative NES) and appear in the source data csv
      category = dplyr::case_when(
        padj < 0.05 & NES > 0 ~ "mortality_sig",
        padj < 0.05 & NES < 0 ~ "survival_sig",
        NES > 0                ~ "mortality_ns",
        TRUE                   ~ "survival_ns"
      ),
      category = factor(
        category,
        levels = c("mortality_sig", "survival_sig", "mortality_ns", "survival_ns")
      )
    )

  ## ---- Main bar plot, no legend ----
  p_main <- ggplot(
    data = df_to_plot_clean,
    aes(x = NES, y = reorder(pathway_label, NES))
  ) +
    geom_col(aes(fill = category, color = category), linewidth = 0.5, width = 0.7) +
    geom_vline(xintercept = 0) +
    scale_x_continuous(limits = c(-3, 3), expand = c(0, 0),
                       breaks = if (!is.null(x_breaks)) x_breaks else if (text_size < 17) c(-2, 0, 2) else -3:3) +
    scale_fill_manual(
      values = c(
        "mortality_sig" = "orangered", "survival_sig" = "royalblue",
        "mortality_ns"  = "white",     "survival_ns"   = "white"
      )
    ) +
    scale_color_manual(
      values = c(
        "mortality_sig" = "orangered", "survival_sig" = "royalblue",
        "mortality_ns"  = "orangered", "survival_ns"   = "royalblue"
      )
    ) +
    labs(
      x = "GSEA normalized\nenrichment score",
      y = "",
      title = cohort_title
    ) +
    theme_bw() +
    gsea_clean_theme_fn(text_size) +
    theme(
      panel.border = element_rect(linewidth = BORDER_LINEWIDTH, fill = NA, colour = "black"),
      legend.position = "none"
    )

  legend_filled <- make_legend_grob(
    rows = list(
      list(fill = "orangered", label = up_label),
      list(fill = "royalblue", label = down_label)
    ),
    keywidth_cm = 1.0 * sc, keyheight_cm = 0.4 * sc,
    row_gap_cm = 0.5 * sc, text_size = text_size, vp_width_cm = legend_vp_cm
  )

  legend_hollow <- make_legend_grob(
    rows = list(
      list(fill = "white", border = "orangered",
           label = if (hollow_block || identical(blue_hollow_label, "")) "" else "Not significant"),
      list(fill = "white", border = "royalblue",
           label = if (hollow_block) "" else blue_hollow_label)
    ),
    keywidth_cm = 1.0 * sc, keyheight_cm = 0.4 * sc,
    row_gap_cm = 0.5 * sc, text_size = text_size, vp_width_cm = legend_vp_cm,
    center_text = if (!hollow_block && identical(blue_hollow_label, "")) "Not significant" else NULL,
    center_lines = if (hollow_block) list("Not significant", blue_hollow_label) else NULL
  )

  legend_stack <- cowplot::plot_grid(
    NULL, legend_filled, legend_hollow, NULL,
    ncol = 1, rel_heights = c(1.5, 1, 1, 1.5)
  )

  ## White backing rect avoids a faint gray seam ragg can draw at the boundary
  ## between the two plot_grid cells.
  p2_clean <- cowplot::ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
    cowplot::draw_grob(grid::rectGrob(gp = grid::gpar(fill = "white", col = NA))) +
    cowplot::draw_plot(
      cowplot::plot_grid(p_main, legend_stack, ncol = 2, rel_widths = c(4, legend_rel_width))
    )

  list(bar = p_main, panel = p2_clean)
}
