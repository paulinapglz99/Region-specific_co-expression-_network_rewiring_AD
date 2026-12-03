# Figures of analyses 1-3 and 6: network comparisons between AD and CT.
# Each figure goes to its own folder, with one file per panel (save_figure).
# Panels have no titles: what each one shows goes in the figure legend
# (docs/paper_design.md).
# Figure 1:
#   a. Schematic made by hand (docs/figures/figure1a.pdf): not made here, it
#      is inserted as an image and copied to the figure folder as 1a.pdf
#   b. Rewiring index (matched n), regions ordered by mean index
#   c. Network structure: Spearman rho of gene degree vs NMI of Leiden
#      communities, AD vs CT (matched n)
#   d. Mean degree: arrow from the CT network to the mean of the AD networks
#   e. Overlap of the robust rewired genes (analysis 4) between pairs of
#      regions: odds ratio (Fisher) within the genes tested in both regions
# Panels a-c of supplementary figure S3 (robustness), saved as ggplot objects
# for plot_figureS3.R, which joins them with those of plot_networks_de.R:
#   a. Reference curve J_ref(n) (calibration)
#   b. Edge Jaccard AD vs CT (matched n), with the prediction on the direct J
#   c. Rewiring index with n = 90 in every network (equal_n)

library(dplyr)
library(tidyr)
library(purrr)
library(vroom)
library(patchwork)
source(snakemake@input[["theme"]])

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

study_of <- unlist(snakemake@params[["study_of"]]) # region -> study

index <- vroom(snakemake@input[["index"]], col_types = cols(design = "c", region = "c", replicate = "c", net_x = "c", net_y = "c", .default = "d")) |>
  mutate(study = study_of[region]) |>
  set_pub_levels()
curve <- vroom(snakemake@input[["curve"]], col_types = cols(table = "c", group = "c", role = "c", replicate = "c", .default = "d"))
region_order <- vroom(snakemake@input[["order"]], col_types = cols(replicate = "c", order = "c", reference_order = "c", same_order = "l", .default = "d"))
prediction <- vroom(snakemake@input[["prediction"]], col_types = cols(metric = "c", more_rewired = "c", less_rewired = "c", holds = "l", .default = "d"))
genes <- vroom(snakemake@input[["genes"]], col_select = c(region, gene, robust_rewired), col_types = cols(region = "c", gene = "c", robust_rewired = "l")) |>
  mutate(region = unname(REGION_LABELS[region])) # same labels as matched$region

matched <- filter(index, design == "matched")
equal_n <- filter(index, design == "equal_n")


# ---- Shared pieces -------------------------------------------------------------

# 10 replicates as small points + mean and SD in black
replicate_points <- function(data, y) {
  summary <- data |>
    group_by(study, region) |>
    summarise(mean = mean({{ y }}), sd = sd({{ y }}), .groups = "drop")
  list(
    geom_point(
      data = data, aes(x = region, y = {{ y }}, colour = region),
      position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.7, alpha = 0.8
    ),
    geom_errorbar(
      data = summary, aes(x = region, ymin = mean - sd, ymax = mean + sd),
      width = 0.25, linewidth = PUB_LINE_WIDTH, inherit.aes = FALSE
    ),
    geom_point(data = summary, aes(x = region, y = mean), size = 1.2, inherit.aes = FALSE),
    scale_colour_manual(values = COL_REGION, guide = "none"),
    facet_grid(. ~ study, scales = "free_x", space = "free_x"),
    labs(x = NULL)
  )
}


# Registered prediction (analysis 6): bracket between the two regions with the
# Wilcoxon p, drawn above the highest replicate of `y`
prediction_bracket <- function(data, y, metric) {
  pred <- prediction[prediction$metric == metric, ]
  top <- max(data[[y]][data$region %in% c(pred$more_rewired, pred$less_rewired)])
  height <- top + 0.08 * diff(range(data[[y]]))
  bracket <- tibble(
    study = factor(study_of[[pred$more_rewired]], levels = STUDY_ORDER),
    x = pred$more_rewired, xend = pred$less_rewired, y = height,
    label = sprintf("p = %.2g", pred$p)
  )
  list(
    geom_segment(data = bracket, aes(x = x, xend = xend, y = y, yend = y), linewidth = PUB_LINE_WIDTH, inherit.aes = FALSE),
    geom_text(
      data = bracket, aes(x = 1.5, y = y, label = label), vjust = -0.3,
      size = PUB_LABEL_SIZE, lineheight = 0.9, inherit.aes = FALSE
    ),
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))),
    coord_cartesian(clip = "off")
  )
}


# ---- Panels ----------------------------------------------------------------------

p_jaccard <- ggplot() +
  replicate_points(matched, jaccard) +
  prediction_bracket(matched, "jaccard", "jaccard") +
  labs(y = "Edge Jaccard (J)") +
  theme_pub()

curve_means <- curve |>
  group_by(table, group, role, n) |>
  summarise(jaccard = mean(jaccard), .groups = "drop") |>
  # Validation labels: the smallest n above-left of its point, the rest below-right,
  # so the labels of close points do not overlap
  arrange(role, n) |>
  group_by(role) |>
  mutate(
    label_hjust = if_else(row_number() == 1, 1.2, -0.2),
    label_vjust = if_else(row_number() == 1, -0.6, 1.6)
  ) |>
  ungroup()
p_curve <- ggplot(curve, aes(x = n, y = jaccard)) +
  geom_smooth(
    data = filter(curve, role == "calibration"),
    method = "lm", formula = y ~ log(x), # same model as rewiring_index.R
    se = FALSE, colour = INK_SECONDARY, linewidth = 0.4 # over the calibrated n only
  ) +
  geom_point(aes(shape = role), size = 0.7, alpha = 0.6, colour = INK_SECONDARY) +
  geom_point(data = curve_means, aes(shape = role), size = 1.6, fill = "white") +
  geom_text(
    data = filter(curve_means, role == "validation"),
    aes(label = relabel_regions(sub("_", " ", group)), hjust = label_hjust, vjust = label_vjust), size = PUB_LABEL_SIZE
  ) +
  scale_shape_manual(values = c(calibration = 16, validation = 21), name = NULL) +
  scale_x_continuous(limits = c(40, 145), breaks = c(60, 80, 100, 120, 140)) +
  labs(x = "n", y = expression(J[ref](n))) +
  theme_pub() +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1))

# Regions as rows, ordered by mean index within each study (top = least rewired)
index_summary <- matched |>
  group_by(study, region) |>
  summarise(mean = mean(index), sd = sd(index), .groups = "drop")
index_rows <- index_summary |> arrange(study, mean) |> pull(region) |> as.character()
p_index <- ggplot(mutate(matched, region = factor(region, levels = index_rows)), aes(y = region)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = PUB_LINE_WIDTH, colour = COL_NEUTRAL) +
  geom_point(aes(x = index, colour = region), position = position_jitter(width = 0, height = 0.12, seed = 1), size = 0.9, alpha = 0.6) +
  geom_errorbar(
    data = mutate(index_summary, region = factor(region, levels = index_rows)),
    aes(xmin = mean - sd, xmax = mean + sd), width = 0, linewidth = 0.6, orientation = "y"
  ) +
  geom_point(
    data = mutate(index_summary, region = factor(region, levels = index_rows)),
    aes(x = mean, fill = region), shape = 21, size = 1.6, stroke = 0.4, colour = INK
  ) +
  scale_colour_manual(values = COL_REGION, guide = "none") +
  scale_fill_manual(values = COL_REGION, guide = "none") +
  facet_grid(study ~ ., scales = "free_y", space = "free_y") +
  labs(x = expression("Rewiring index, " * J(AD, CT) / J[ref](n)), y = NULL) +
  theme_pub() +
  # No study strips: the gap between the facets separates ROSMAP (top) and Mayo
  theme(strip.text.y = element_blank())

# Same region order as with matched n: goes in the legend of Figure S3
message(
  "equal_n: same region order as with matched n in ", sum(region_order$same_order), " of ",
  nrow(region_order), " replicates (mean Kendall tau = ", round(mean(region_order$kendall_tau), 2), ")"
)
p_equal_n <- ggplot() +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = PUB_LINE_WIDTH, colour = COL_NEUTRAL) +
  replicate_points(equal_n, index) +
  labs(y = expression(J(AD, CT) / J[ref](90))) +
  theme_pub()

# Structure: degree correlation (x) vs community agreement (y), one point per
# AD replicate, the mean of each region as a large point with its label, and a
# normal 68% ellipse (about 1 s.d.) per region
structure_means <- matched |>
  group_by(study, region) |>
  summarise(spearman_degree = mean(spearman_degree), nmi = mean(nmi), .groups = "drop")
p_structure <- ggplot(matched, aes(x = spearman_degree, y = nmi, colour = region)) +
  stat_ellipse(aes(fill = region), geom = "polygon", type = "norm", level = 0.68, alpha = 0.15, linewidth = 0.3) +
  geom_point(size = 0.8, alpha = 0.7) +
  geom_point(data = structure_means, aes(fill = region), shape = 21, size = 1.6, stroke = 0.4, colour = INK) +
  # No colour legend: same region colours as panel b
  scale_colour_manual(values = COL_REGION, guide = "none") +
  scale_fill_manual(values = COL_REGION, guide = "none") +
  labs(x = "Degree, Spearman ρ (AD vs CT)", y = "Communities, NMI (AD vs CT)") +
  theme_pub()

# Density: arrow from the CT network to the mean of the 10 AD networks, with
# the AD replicates as small points (same row order as panel b)
degree_summary <- matched |>
  group_by(study, region) |>
  summarise(ct = first(mean_degree_y), ad = mean(mean_degree_x), .groups = "drop") |>
  mutate(region = factor(region, levels = index_rows))
p_degree <- ggplot(mutate(matched, region = factor(region, levels = index_rows)), aes(y = region)) +
  geom_segment(
    data = degree_summary, aes(x = ct, xend = ad, yend = region),
    arrow = arrow(length = unit(1.5, "mm"), type = "closed"), linewidth = 0.5, colour = COL_NEUTRAL
  ) +
  geom_point(aes(x = mean_degree_x, colour = "AD"), position = position_jitter(width = 0, height = 0.12, seed = 1), size = 0.8, alpha = 0.5) +
  geom_point(data = degree_summary, aes(x = ct, colour = "CT"), size = 2.5) +
  geom_point(data = degree_summary, aes(x = ad, colour = "AD"), size = 2.5) +
  scale_colour_dx(breaks = DX_ORDER) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  facet_grid(study ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Mean degree", y = NULL) +
  theme_pub() +
  # Legend inside, in the empty upper-left corner (low degrees of the ROSMAP rows)
  theme(
    strip.text.y = element_blank(), legend.title = element_blank(), # no study strips, as in panel b
    legend.position = "inside", legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1),
    legend.direction = "vertical", legend.key.size = unit(3, "mm")
  )

# Overlap of the robust rewired genes between each pair of regions. Universe:
# genes tested in both regions (degree filter of analysis 4). Fisher's exact
# test, BH across the 10 pairs. Lower triangle: odds ratio (colour) and genes
# in common (number); diagonal: robust rewired genes of the region
regions <- levels(matched$region)
pair_test <- function(r1, r2) {
  both <- inner_join(filter(genes, region == r1), filter(genes, region == r2), by = "gene")
  test <- fisher.test(table(factor(both$robust_rewired.x, c(TRUE, FALSE)), factor(both$robust_rewired.y, c(TRUE, FALSE))))
  tibble(
    region_x = r1, region_y = r2, universe = nrow(both),
    shared = sum(both$robust_rewired.x & both$robust_rewired.y),
    odds_ratio = unname(test$estimate), p = test$p.value
  )
}
pairs <- combn(regions, 2, simplify = FALSE)
overlap <- map(pairs, \(r) pair_test(r[[1]], r[[2]])) |>
  list_rbind() |>
  mutate(p_adj = p.adjust(p, "BH"))
message("Overlap of robust rewired genes between regions:")
print(as.data.frame(overlap))
diagonal <- genes |>
  filter(robust_rewired) |>
  count(region, name = "shared") |>
  transmute(region_x = region, region_y = region, shared)
# Lower triangle: x = first region in the order, y = second one, top to bottom
overlap_plot <- bind_rows(overlap, diagonal) |>
  mutate(
    region_x = factor(region_x, levels = regions),
    region_y = factor(region_y, levels = rev(regions)),
    label = if_else(region_x == region_y, as.character(shared), paste0(shared, if_else(p_adj < 0.05, "*", ""))),
    diagonal = region_x == region_y
  )
p_overlap <- ggplot(overlap_plot, aes(x = region_x, y = region_y)) +
  geom_tile(data = filter(overlap_plot, !diagonal), aes(fill = odds_ratio), colour = "white", linewidth = 0.5) +
  geom_tile(data = filter(overlap_plot, diagonal), fill = "grey92", colour = "white", linewidth = 0.5) +
  geom_text(aes(label = label, fontface = if_else(diagonal, "bold", "plain")), size = PUB_LABEL_SIZE) +
  scale_fill_gradient(low = "white", high = NPG[["red"]], limits = c(1, NA), name = "Odds ratio") +
  coord_equal() +
  labs(x = NULL, y = NULL) +
  theme_pub() +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
    # Odds ratio legend (the numbers are genes in common) in the empty upper triangle
    legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1),
    legend.direction = "horizontal", legend.title.position = "top", legend.key.height = unit(2, "mm"), legend.key.width = unit(4, "mm"),
    axis.text.x = element_blank() # columns = same regions as the rows (diagonal)
  )


# ---- Figure ---------------------------------------------------------------------

# Panel a: the hand-made schematic (docs/figures/figure1a.pdf), first page,
# drawn as an image that keeps its aspect ratio. Rendered at FIG_DPI for the
# size it takes in the figure (half the page width), not for the size of the
# original page, which can be large (a big page at 600 dpi takes gigabytes).
# A copy goes to the figure folder as 1a.pdf, so the folder has every panel
schematic_file <- snakemake@input[["schematic"]]
page_width_in <- pdftools::pdf_pagesize(schematic_file)$width[[1]] / 72 # points -> inches
panel_width_in <- FIG_WIDTH[["double"]] / 2 / 25.4 # mm -> inches
render_dpi <- FIG_DPI * panel_width_in / page_width_in
schematic <- pdftools::pdf_render_page(schematic_file, page = 1, dpi = render_dpi, numeric = TRUE)
p_schematic <- wrap_elements(full = grid::rasterGrob(schematic, interpolate = TRUE))
dir.create(dirname(snakemake@output[["figure"]]), showWarnings = FALSE, recursive = TRUE)
invisible(file.copy(schematic_file, file.path(dirname(snakemake@output[["figure"]]), "1a.pdf"), overwrite = TRUE))

# Rows: schematic | rewiring index (main panel); structure | density | overlap
# of rewired genes between regions
figure <- (p_schematic | p_index) / ((p_structure | p_degree | p_overlap) + plot_layout(widths = c(1.15, 1, 1))) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = PUB_TAG_SIZE, face = "bold"))
save_figure(
  figure, list(b = p_index, c = p_structure, d = p_degree, e = p_overlap),
  dir = dirname(snakemake@output[["figure"]]), id = "1", height = 135
)

# Panels a-c of Figure S3
saveRDS(list(a = p_curve, b = p_jaccard, c = p_equal_n), snakemake@output[["s3_panels"]])
