# Supplementary figure S2: calibration and robustness of the main results.
# Joins the panels that plot_network_metrics.R and plot_networks_de.R save as
# ggplot objects (no titles: what each one shows goes in the figure legend):
#   a. Reference curve J_ref(n) (calibration)
#   b. Edge Jaccard AD vs CT (matched n), with the prediction on the direct J
#   c. Rewiring index with n = 90 in every network (equal_n)
#   d. Odds ratio rewired x DE with the top 5%, 10% and 20% as "rewired"
#   e. Odds ratio of each AD replicate, next to the one of the mean (top 10%)
# Rows: a | b | c (rewiring index, Figure 1) and d | e (rewiring vs DE, Figure 2)

library(patchwork)
source(snakemake@input[["theme"]])

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

panels <- c(
  readRDS(snakemake@input[["index_panels"]]), # a, b, c
  readRDS(snakemake@input[["de_panels"]]) # d, e
)
stopifnot(identical(names(panels), c("a", "b", "c", "d", "e")))

top_row <- (panels$a | panels$b | panels$c) + plot_layout(widths = c(1, 1.3, 0.9))
figure <- top_row / (panels$d | panels$e) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = PUB_TAG_SIZE, face = "bold"))

save_figure(
  figure, panels,
  dir = dirname(snakemake@output[["figure"]]), id = "S2", height = 140
)
