# Panels have no titles: what each one shows goes in the figure legend
# (docs/paper_design.md).
# Figure 2: what is rewired.
#   a. Shared core: genes robustly rewired in >= core_min_regions regions; a
#      tile per region where the gene is robustly rewired, a dot if it is DE there
#   b. CT modules (Leiden communities of CT_all), labelled with their most
#      significant GO term: colour = how well the module holds together in AD
#      compared with two samples of the same group (1 = as by chance; grey = no
#      reference, Mayo); black border = q < 0.05; dot = odds ratio of rewired
#      genes in the module (filled if q < 0.05); dagger = top term with q >= 0.05
#   c. Rewired genes (top 10%) and DE: % DE observed vs expected (stratified
#      null), * if q < 0.05; Mayo faded (no gene-level noise correction)
#   d. One gene of the shared core (config modules: example): left, its CT
#      neighbours lost in AD (blue) and kept (grey), and its AD neighbours gained
#      (red) in one region, each coloured by its CT module (as in b); right,
#      neighbours lost, kept and gained in every region
# Panels d and e of supplementary figure S2 (robustness of analysis 4), saved
# as ggplot objects for plot_figureS2.R:
#   d. Odds ratio rewired x DE with the top 5%, 10% and 20% as "rewired"
#   e. Odds ratio of each AD replicate, next to the one of the mean (top 10%)

library(dplyr)
library(tidyr)
library(purrr)
library(vroom)
library(patchwork)
source(snakemake@input[["theme"]])
source(snakemake@input[["ego_plot"]])

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

study_of <- unlist(snakemake@params[["study_of"]])
core_min <- snakemake@params[["core_min_regions"]]
add_study <- \(df) df |> mutate(study = study_of[region]) |> set_pub_levels()
no_axis_lines <- theme(axis.line = element_blank(), axis.ticks = element_blank())

genes <- vroom(snakemake@input[["genes"]], col_types = cols(region = "c", gene = "c", symbol = "c", .default = "?"))
modules <- vroom(snakemake@input[["modules"]], col_types = cols(region = "c", module = "c", description = "c", .default = "?"))
all_rewiring_tests <- vroom(snakemake@input[["rewiring_tests"]], col_types = cols(region = "c", main = "l")) |>
  add_study()
rewiring_tests <- filter(all_rewiring_tests, main)
rewiring_replicates <- vroom(snakemake@input[["rewiring_replicates"]], col_types = cols(region = "c", replicate = "c")) |>
  add_study()
neighbors <- vroom(snakemake@input[["neighbors"]], col_types = cols(gene = "c", region = "c", neighbor = "c", class = "c"))
example_membership <- vroom(snakemake@input[["example_membership"]], col_types = cols(region = "c", gene = "c", module = "c"))
example_region <- snakemake@params[["example_region"]]


# ---- a. Shared core -----------------------------------------------------------

core <- genes |>
  group_by(gene) |>
  filter(sum(robust_rewired) >= core_min) |>
  ungroup() |>
  mutate(symbol = coalesce(symbol, gene))
if (anyDuplicated(distinct(core, gene, symbol)$symbol)) {
  core <- mutate(core, symbol = paste(symbol, gene))
}
# Genes in more regions on top; inside, by the pattern of regions
gene_order <- core |>
  mutate(bit = robust_rewired * 2^(match(region, rev(REGION_ORDER)) - 1)) |>
  group_by(symbol) |>
  summarise(n = sum(robust_rewired), pattern = sum(bit)) |>
  arrange(n, pattern) |>
  pull(symbol)
core <- core |>
  select(region, symbol, robust_rewired, is_de) |>
  complete(region, symbol, fill = list(robust_rewired = FALSE, is_de = FALSE)) |>
  mutate(symbol = factor(symbol, levels = gene_order)) |>
  add_study()
message(length(gene_order), " genes robustly rewired in >= ", core_min, " regions")

p_core <- ggplot(core, aes(region, symbol)) +
  geom_tile(aes(fill = if_else(robust_rewired, as.character(region), NA_character_)),
            colour = "white", linewidth = 0.4) +
  geom_point(data = filter(core, robust_rewired, is_de), size = 0.7, colour = INK) +
  scale_fill_manual(values = COL_REGION, na.value = "grey93", guide = "none") +
  facet_grid(. ~ study, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL) +
  theme_pub() +
  no_axis_lines +
  theme(axis.text.y = element_text(face = "italic", size = PUB_BASE_SIZE),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text = element_blank()) # cohorts: the gap between columns, as in b


# ---- b. CT modules ------------------------------------------------------------

shorten_label <- function(x, width) {
  vapply(x, \(term) {
    if (nchar(term) <= width) return(term)
    cut <- substr(term, 1, width)
    paste0(sub("[ ,-]+[^ ,-]*$", "", cut), "\u2026")
  }, "", USE.NAMES = FALSE)
}

# Label: top GO term; two modules of one region with the same term are numbered
# by size (ego_plot.R)
mods <- module_labels(modules) |>
  add_study()
# Rows: terms found in more regions on top, then by mean relative cohesion
row_order <- mods |>
  group_by(label) |>
  summarise(k = n(), m = mean(c(relative_cohesion, 1), na.rm = TRUE)) |>
  arrange(k, desc(m)) |>
  pull(label)
mods <- mutate(mods, label = factor(label, levels = row_order))
# Symmetric on the log scale around 1
max_log <- max(abs(log(mods$relative_cohesion)), na.rm = TRUE)
ratio_limits <- exp(c(-1, 1) * max_log)

p_modules <- ggplot(mods, aes(region, label)) +
  geom_tile(aes(fill = relative_cohesion), colour = "white", linewidth = 0.4) +
  geom_tile(data = filter(mods, cohesion_p_adj < 0.05), fill = NA, colour = INK, linewidth = 0.4,
            width = 0.9, height = 0.9) +
  geom_point(aes(size = rewired_or, shape = rewired_p_adj < 0.05), colour = INK, stroke = 0.3) +
  geom_text(data = filter(mods, !term_significant), label = "†", nudge_x = 0.36, nudge_y = 0.2,
            size = PUB_LABEL_SIZE, colour = INK_SECONDARY) +
  scale_fill_gradient2(low = NPG[["red"]], mid = "white", high = NPG[["blue"]], midpoint = 1,
                       transform = "log", limits = ratio_limits, breaks = c(0.8, 1, 1.25),
                       na.value = "grey85", name = "Module cohesion in AD\n(relative to chance)") +
  scale_size_area(max_size = 3, breaks = c(0.5, 1, 2), name = "Rewired genes\n(odds ratio)") +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c(`FALSE` = "q ≥ 0.05", `TRUE` = "q < 0.05"),
                     name = NULL, na.translate = FALSE) +
  # One line per term (two-line names overlap at 7 pt): long names are cut at a
  # word and end in "..."; the full names are in table T2
  scale_y_discrete(labels = \(x) shorten_label(x, 48)) +
  facet_grid(. ~ study, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL) +
  guides(
    fill = guide_colourbar(direction = "horizontal", title.position = "top", barwidth = unit(20, "mm"),
                           barheight = unit(2, "mm"), order = 1),
    size = guide_legend(order = 2),
    shape = guide_legend(override.aes = list(size = 2), order = 3)
  ) +
  theme_pub() +
  no_axis_lines +
  theme(axis.text.y = element_text(size = PUB_BASE_SIZE, lineheight = 0.8),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        legend.position = "right", legend.justification = "top", legend.box = "vertical",
        strip.text = element_blank()) # cohorts: the gap between columns


# ---- c. Rewired genes and DE ----------------------------------------------------

de <- rewiring_tests |>
  mutate(observed = n_both / n_set, expected = expected_both / n_set,
         region = factor(region, levels = rev(levels(region))))

p_de <- ggplot(de, aes(y = region)) +
  geom_segment(aes(x = expected, xend = observed, yend = region), colour = COL_NEUTRAL, linewidth = PUB_MAX_LINE_WIDTH) +
  geom_point(aes(x = expected), shape = 21, fill = "white", colour = INK, size = 1.6) +
  geom_point(aes(x = observed, fill = region, alpha = noise_interpretable), shape = 21, size = 2.2, colour = INK) +
  geom_text(aes(x = pmax(observed, expected), label = if_else(p_adj < 0.05, "*", "")),
            hjust = -0.6, vjust = 0.75, size = 3) +
  scale_fill_manual(values = COL_REGION, guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0.05, 0.12))) +
  facet_grid(study ~ ., scales = "free_y", space = "free_y") +
  labs(x = "DE genes among the rewired genes", y = NULL) +
  theme_pub() +
  theme(strip.text.y = element_blank()) # cohorts: the gap between rows, as in a and b


# ---- d, e. One gene: neighbours lost, kept and gained ----------------------------

symbols <- distinct(genes, gene, symbol) |> filter(!is.na(symbol)) |> distinct(gene, .keep_all = TRUE)
example_gene <- unique(neighbors$gene)
example_symbol <- coalesce(symbols$symbol[match(example_gene, symbols$gene)], example_gene)

ego <- ego_groups(neighbors, example_membership, modules, symbols, example_region)
fills <- module_fills(ego)
ego <- ego_layout(ego, fills)
message(example_symbol, " in ", example_region, ":")
print(count(ego, class, group), n = Inf)
p_ego <- ego_plot(ego, fills, example_symbol, REGION_LABELS[[example_region]])

counts <- neighbors |>
  filter(!is.na(class)) |>
  count(region, class) |>
  add_study() |>
  mutate(region = factor(region, levels = rev(levels(region))),
         class = factor(class, levels = names(COL_CLASS)))
p_counts <- ggplot(counts, aes(n, region, fill = class)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = COL_CLASS, labels = c(lost = "Lost", kept = "Kept", gained = "Gained"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  facet_grid(study ~ ., scales = "free_y", space = "free_y") +
  labs(x = paste(example_symbol, "neighbours"), y = NULL) +
  theme_pub() +
  theme(strip.text.y = element_blank(), legend.position = "none") # cohorts: the gap between rows; colours: legend of d


# ---- Figure ---------------------------------------------------------------------

# wrap_elements(): panel c is not aligned with the long term names of b, so
# it sits next to its letter and uses the whole width
# d and e are wrapped so each letter sits at the top-left corner of its panel
top <- (p_core | (p_modules / wrap_elements(full = p_de + theme(plot.margin = margin(6, 2, 2, 2, "mm"))) +
                    plot_layout(heights = c(4.6, 1)))) +
  plot_layout(widths = c(1.25, 2.6))
bottom <- (wrap_elements(full = p_ego) | wrap_elements(full = p_counts)) +
  plot_layout(widths = c(2.8, 1))
figure <- (top / bottom) +
  plot_layout(heights = c(1.7, 1.3)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = PUB_TAG_SIZE, face = "bold"))

save_figure(
  figure, list(a = p_core, b = p_modules, c = p_de, d = p_ego, e = p_counts),
  dir = dirname(snakemake@output[["figure"]]), id = "2", height = FIG_MAX_HEIGHT,
  panel_width = c(a = 45, b = FIG_WIDTH[["onehalf"]], c = FIG_WIDTH[["single"]], d = 135, e = 50),
  panel_height = c(a = 150, b = 130, c = 50, d = 70, e = 50)
)


# ---- Figure S2, panels d and e: robustness of analysis 4 --------------------

or_axis <- list(
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = PUB_LINE_WIDTH, colour = COL_NEUTRAL),
  scale_y_log10(breaks = c(0.25, 0.5, 0.7, 1, 1.5, 2, 3, 4)),
  labs(y = "Odds ratio, rewired × DE (log)")
)

# d. Same test with other top fractions
thresholds <- all_rewiring_tests |>
  mutate(
    threshold = factor(paste0(100 * top_fraction, "%"), levels = paste0(100 * sort(unique(top_fraction)), "%")),
    significant = if_else(p_adj < 0.05, "q < 0.05", "q ≥ 0.05")
  )
p_thresholds <- ggplot(thresholds, aes(x = threshold, y = odds_ratio, group = region, colour = region)) +
  or_axis +
  geom_line(linewidth = 0.4) +
  geom_point(aes(shape = significant), size = 1.6, fill = "white") +
  scale_colour_manual(values = COL_REGION, name = NULL) +
  scale_shape_manual(values = c("q < 0.05" = 16, "q ≥ 0.05" = 21), name = NULL) +
  labs(x = "Rewired genes = top ...") +
  theme_pub()

# e. Each AD replicate alone vs the mean of the 10 (main test)
p_replicates <- ggplot(rewiring_replicates, aes(x = region, y = odds_ratio)) +
  or_axis +
  geom_point(
    aes(colour = region),
    position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.8, alpha = 0.8
  ) +
  geom_point(data = rewiring_tests, shape = 23, size = 2, fill = "white", colour = INK) +
  scale_colour_manual(values = COL_REGION, guide = "none") +
  facet_grid(. ~ study, scales = "free_x", space = "free_x") +
  labs(x = NULL) +
  theme_pub()

saveRDS(list(d = p_thresholds, e = p_replicates), snakemake@output[["s2_panels"]])
