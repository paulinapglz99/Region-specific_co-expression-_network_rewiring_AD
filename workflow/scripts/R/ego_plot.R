# Ego network of one gene in one region (Figure 2d, Figure S3): its CT neighbours
# lost in AD and kept, and its AD neighbours gained, each coloured by its CT
# module. Needs theme_pub.R (colours, sizes) and dplyr.

COL_CLASS <- c(lost = COL_DX[["CT"]], kept = "grey55", gained = COL_DX[["AD"]])
CLASS_LABELS <- c(lost = "Lost in AD", kept = "Kept", gained = "Gained in AD")
OTHER_GROUPS <- c(small = "Small module (< 50 genes)", none = "No edges in CT")
# Module colours: Okabe-Ito and Tol muted, without yellow or pale colours (OUP
# artwork guidance), and not the region or diagnosis colours
MODULE_PALETTE <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#882255", "#8C6D31", "#44AA99",
                    "#999933", "#D55E00", "#332288")

capitalise_one <- \(x) paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
wrap_label <- \(x, width) vapply(strwrap(x, width, simplify = FALSE), paste, "", collapse = "\n")

# Label of every module: its top GO term, capitalised; two modules of one region
# with the same term are numbered by size (as in Figure 2b)
module_labels <- function(modules) {
  modules |>
    mutate(description = capitalise_one(coalesce(description, "no GO term"))) |>
    group_by(region, description) |>
    mutate(label = if (n() > 1) paste0(description, " (", row_number(), ")") else description) |>
    ungroup()
}

# Neighbours of the gene in one region, with symbol, class and group (module label)
ego_groups <- function(neighbors, membership, modules, symbols, region) {
  labels <- module_labels(modules) |> filter(region == !!region) |> select(module, label)
  neighbors |>
    filter(region == !!region, !is.na(class)) |>
    left_join(select(filter(membership, region == !!region), gene, module, tested), by = c(neighbor = "gene")) |>
    left_join(labels, by = "module") |>
    mutate(
      symbol = coalesce(symbols$symbol[match(neighbor, symbols$gene)], neighbor),
      group = case_when(is.na(module) ~ OTHER_GROUPS[["none"]], !tested ~ OTHER_GROUPS[["small"]], TRUE ~ label),
      class = factor(class, levels = names(COL_CLASS))
    )
}

# Fill of each group: modules by number of neighbours, then the two grey groups
module_fills <- function(ego) {
  levels <- ego |> count(group, sort = TRUE) |> pull(group)
  modules <- setdiff(levels, OTHER_GROUPS)
  other <- intersect(OTHER_GROUPS, levels)
  c(setNames(rep_len(MODULE_PALETTE, length(modules)), modules),
    setNames(c("grey70", "grey90")[match(other, OTHER_GROUPS)], other))
}

# Neighbours on a circle, all with the same angular step, counterclockwise from
# an empty arc at the bottom: gained (right side, from the bottom up), kept (top),
# lost (left side, down to the bottom), grouped by module inside each class and
# with a gap between classes. Lost always ends bottom left and gained starts
# bottom right, however many neighbours each class has
ego_layout <- function(ego, fills, class_gap = 6, bottom_gap = 18) {
  ego <- ego |>
    mutate(group = factor(group, levels = names(fills))) |>
    arrange(class, group, symbol)
  n <- table(ego$class)
  step <- (360 - 2 * class_gap - bottom_gap) / nrow(ego)
  gained_start <- -90 + bottom_gap / 2
  kept_start <- gained_start + n[["gained"]] * step + class_gap
  lost_start <- kept_start + n[["kept"]] * step + class_gap
  ego |>
    group_by(class) |>
    mutate(angle = {
      i <- seq_len(n()) - 0.5
      switch(as.character(first(class)),
             gained = gained_start + n[["gained"]] * step - i * step, # first group next to kept
             kept = kept_start + n[["kept"]] * step - i * step,
             lost = lost_start + i * step)
    }) |>
    ungroup() |>
    mutate(x = cos(angle * pi / 180), y = sin(angle * pi / 180),
           text_angle = if_else(x < 0, angle - 180, angle), hjust = if_else(x < 0, 1, 0))
}

# show_labels = FALSE: no gene names (when they do not fit at PUB_BASE_SIZE).
# The class of each neighbour (line colour) is in the legend with its count.
ego_plot <- function(ego, fills, center, region_label, show_labels = TRUE, point_size = 1.6,
                     legend_position = "right", legend_wrap = 34) {
  counts <- table(factor(ego$class, levels = names(COL_CLASS)))
  class_labels <- sprintf("%s (%d)", CLASS_LABELS[names(COL_CLASS)], as.integer(counts))
  reach <- if (show_labels) 1.6 else 1.15 # room for the names around the circle
  p <- ggplot(ego) +
    geom_segment(aes(x = 0, y = 0, xend = x, yend = y, colour = class), linewidth = PUB_LINE_WIDTH) +
    geom_point(aes(x, y, fill = group), shape = 21, size = point_size, stroke = 0.2)
  if (show_labels) {
    p <- p + geom_text(aes(1.1 * x, 1.1 * y, label = symbol, angle = text_angle, hjust = hjust),
                       size = PUB_LABEL_SIZE, fontface = "italic")
  }
  p +
    annotate("point", x = 0, y = 0, shape = 21, size = 3.5, fill = "white", stroke = 0.5) +
    annotate("text", x = 0, y = -0.15, label = center, fontface = "bold.italic", size = PUB_LABEL_SIZE) +
    annotate("text", x = -reach, y = reach, label = region_label, fontface = "bold", size = PUB_LABEL_SIZE,
             hjust = 0, vjust = 1) +
    scale_colour_manual(values = COL_CLASS, labels = class_labels, drop = FALSE, name = "Neighbour") +
    scale_fill_manual(values = fills, labels = \(x) wrap_label(x, legend_wrap), name = "CT module of the neighbour") +
    coord_equal(xlim = c(-reach, reach), ylim = c(-reach, reach), clip = "off") +
    guides(colour = guide_legend(ncol = 1, title.position = "top", order = 1,
                                 override.aes = list(linewidth = PUB_MAX_LINE_WIDTH)),
           fill = guide_legend(ncol = 1, title.position = "top", order = 2)) +
    theme_void(base_size = PUB_BASE_SIZE, base_family = PUB_FONT) +
    theme(legend.position = legend_position, legend.key.size = unit(3.5, "mm"),
          legend.text = element_text(size = PUB_BASE_SIZE, lineheight = 0.9),
          legend.key.spacing.y = unit(1.2, "mm"),
          legend.title = element_text(size = PUB_BASE_SIZE),
          legend.box.just = "left")
}
