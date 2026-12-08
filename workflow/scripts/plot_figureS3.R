# Panels have no titles: what each one shows goes in the figure legend
# (docs/paper_design.md).
# Figure S3: neighbours of the example gene of Figure 2d (config modules:
# example) in the other regions, one ego network per region (as Figure 2d):
# CT neighbours lost in AD (blue) and kept (grey), AD neighbours gained (red),
# each coloured by its CT module of that region. Without gene names (table T5).

library(dplyr)
library(purrr)
library(vroom)
library(patchwork)
source(snakemake@input[["theme"]])
source(snakemake@input[["ego_plot"]])

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

example_region <- snakemake@params[["example_region"]]
regions <- setdiff(REGION_ORDER, example_region)

genes <- vroom(snakemake@input[["genes"]], col_types = cols(region = "c", gene = "c", symbol = "c", .default = "?"))
modules <- vroom(snakemake@input[["modules"]], col_types = cols(region = "c", module = "c", description = "c", .default = "?"))
neighbors <- vroom(snakemake@input[["neighbors"]], col_types = cols(gene = "c", region = "c", neighbor = "c", class = "c"))
membership <- map(unlist(snakemake@input[["membership"]]),
                  \(f) vroom(f, col_types = cols(region = "c", gene = "c", module = "c"))) |>
  list_rbind()

symbols <- distinct(genes, gene, symbol) |> filter(!is.na(symbol)) |> distinct(gene, .keep_all = TRUE)
example_gene <- unique(neighbors$gene)
example_symbol <- coalesce(symbols$symbol[match(example_gene, symbols$gene)], example_gene)

panels <- map(regions, \(r) {
  ego <- ego_groups(neighbors, membership, modules, symbols, r)
  fills <- module_fills(ego)
  ego <- ego_layout(ego, fills)
  message(example_symbol, " in ", r, ": ", nrow(ego), " neighbours")
  print(count(ego, class, group), n = Inf)
  # No gene names: up to 105 neighbours do not fit at 7 pt in a quarter page.
  # The neighbours of every region are in supplementary table T5
  ego_plot(ego, fills, example_symbol, REGION_LABELS[[r]], show_labels = FALSE,
           point_size = 1.6, legend_position = "bottom", legend_wrap = 40)
}) |>
  set_names(letters[seq_along(regions)])

figure <- wrap_plots(panels, ncol = 2) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = PUB_TAG_SIZE, face = "bold"))

save_figure(
  figure, panels,
  dir = dirname(snakemake@output[["figure"]]), id = "S3", height = FIG_MAX_HEIGHT,
  panel_width = FIG_WIDTH[["single"]], panel_height = 120
)
message("Saved figure S3 and panels ", paste(names(panels), collapse = ", "), " in ", dirname(snakemake@output[["figure"]]))
