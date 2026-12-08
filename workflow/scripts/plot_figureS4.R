# Panels have no titles: what each one shows goes in the figure legend
# (docs/paper_design.md).
# Figure S4: transcription factors (TF) and the rewiring (regulators_summary.R).
#   a. % TFs among the rewired genes (top 10%), observed vs expected (stratified
#      null), with the odds ratio and q of each region
#   b. Activity change of each TF in AD (msVIPER NES) vs its own log2 FC
#   c. msVIPER NES vs p of every TF, one facet per region
#   d. Within AD, Spearman rho between the activity of each TF in each sample
#      and the severity of its donor (every region x variable)
#   e. The TF with the lowest p in config regulators: example (region and
#      variable): its activity vs the variable in the AD donors

library(dplyr)
library(tidyr)
library(purrr)
library(vroom)
library(patchwork)
source(snakemake@input[["theme"]])

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

study_of <- unlist(snakemake@params[["study_of"]])
example <- snakemake@params[["example"]]
clinical_config <- snakemake@params[["clinical"]][[study_of[[example$region]]]]
add_study <- \(df) df |> mutate(study = study_of[region]) |> set_pub_levels()

tf_rewiring <- vroom(snakemake@input[["tf_rewiring"]], col_types = cols(region = "c", label = "c")) |> add_study()
regulators <- vroom(snakemake@input[["regulators"]], col_types = cols(region = "c", tf = "c", tf_symbol = "c", .default = "?")) |>
  add_study()
clinical <- vroom(snakemake@input[["clinical"]], col_types = cols(region = "c", variable = "c", tf = "c", tf_symbol = "c")) |>
  add_study()
gene_label_size <- PUB_LABEL_SIZE


# ---- a. TFs among the rewired genes ---------------------------------------------

a <- tf_rewiring |>
  filter(label == "rewired") |>
  mutate(observed = n_both / n_label, expected = expected_both / n_label,
         region = factor(region, levels = rev(levels(region))))
p_a <- ggplot(a, aes(y = region)) +
  geom_segment(aes(x = expected, xend = observed, yend = region), colour = COL_NEUTRAL, linewidth = PUB_MAX_LINE_WIDTH) +
  geom_point(aes(x = expected), shape = 21, fill = "white", colour = INK, size = 1.6) +
  geom_point(aes(x = observed, fill = region), shape = 21, size = 2.2, colour = INK) +
  geom_text(aes(x = pmax(observed, expected), label = sprintf("OR %.2f, q = %.2f", odds_ratio, p_adj)),
            hjust = -0.15, size = PUB_LABEL_SIZE, colour = INK_SECONDARY) +
  scale_fill_manual(values = COL_REGION, guide = "none") +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0.05, 0.6))) +
  facet_grid(study ~ ., scales = "free_y", space = "free_y") +
  labs(x = "TFs among the rewired genes", y = NULL) +
  theme_pub() +
  theme(strip.text.y = element_blank()) # cohorts: the gap between rows


# ---- b. Activity vs own expression ----------------------------------------------

with_de <- filter(regulators, !is.na(logFC))
top_b <- with_de |> group_by(region) |> slice_max(abs(nes), n = 2) |> ungroup()
p_b <- ggplot(with_de, aes(logFC, nes)) +
  geom_hline(yintercept = 0, linewidth = PUB_LINE_WIDTH, colour = COL_NEUTRAL) +
  geom_vline(xintercept = 0, linewidth = PUB_LINE_WIDTH, colour = COL_NEUTRAL) +
  geom_point(aes(colour = region, shape = is_de), size = 0.7, alpha = 0.6) +
  geom_text(data = top_b, aes(label = tf_symbol), size = gene_label_size, fontface = "italic",
            vjust = -0.7, check_overlap = TRUE) +
  scale_colour_manual(values = COL_REGION, name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), labels = c(`FALSE` = "not DE", `TRUE` = "DE"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = expression(TF~expression~log[2]~FC~(AD~vs~CT)), y = "Activity change in AD (NES)") +
  theme_pub() +
  theme(legend.position = "right", legend.key.size = unit(3, "mm"))
message("Spearman rho NES vs logFC, all regions: ",
        round(cor(with_de$nes, with_de$logFC, method = "spearman"), 3))


# ---- c. msVIPER per region ----------------------------------------------------------

top_c <- regulators |> group_by(region) |> slice_min(p, n = 3) |> ungroup()
p_c <- ggplot(regulators, aes(nes, -log10(p))) +
  geom_point(aes(colour = region), size = 0.5, alpha = 0.6) +
  geom_text(data = top_c, aes(label = tf_symbol), size = gene_label_size, fontface = "italic",
            vjust = -0.6, check_overlap = TRUE) +
  scale_colour_manual(values = COL_REGION, guide = "none") +
  scale_x_continuous(expand = expansion(mult = 0.45)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.2))) +
  facet_wrap(~region, nrow = 1) +
  coord_cartesian(clip = "off") +
  labs(x = "Activity change in AD (msVIPER NES)", y = expression(-log[10]~p)) +
  theme_pub()


# ---- d. Activity vs severity within AD ---------------------------------------------

d <- clinical |>
  arrange(region, variable) |>
  mutate(panel = factor(paste(region, variable), levels = rev(unique(paste(region, variable)))))
p_d <- ggplot(d, aes(rho, panel)) +
  geom_vline(xintercept = 0, linewidth = PUB_LINE_WIDTH, colour = COL_NEUTRAL) +
  geom_point(aes(colour = p_adj < 0.05), position = position_jitter(width = 0, height = 0.25, seed = 1),
             size = 0.4, alpha = 0.6) +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = COL_DX[["AD"]]),
                      labels = c(`FALSE` = "q ≥ 0.05", `TRUE` = "q < 0.05"), name = NULL) +
  labs(x = "Spearman rho, TF activity vs severity (AD donors)", y = NULL) +
  theme_pub() +
  theme(legend.position = "top", legend.key.size = unit(3, "mm"))


# ---- e. Example: the TF most associated with one variable in one region ---------

top_e <- clinical |>
  filter(region == REGION_LABELS[[example$region]], variable == example$variable) |>
  slice_min(p, n = 1, with_ties = FALSE)
column <- clinical_config$variables[[example$variable]]
values <- vroom(clinical_config$file, delim = ",", col_types = cols(.default = "c")) |>
  transmute(individualID, value = suppressWarnings(as.numeric(.data[[column]]))) |>
  filter(!is.na(value)) |>
  distinct(individualID, .keep_all = TRUE)
samples <- vroom(snakemake@input[["samples"]], col_types = cols(.default = "c")) |> select(specimenID, individualID)
e <- vroom(snakemake@input[["activity"]], col_types = cols(region = "c", diagnosis = "c", tf = "c", specimenID = "c",
                                                           activity = "d")) |>
  filter(tf == top_e$tf, diagnosis == "AD") |>
  inner_join(samples, by = "specimenID") |>
  inner_join(values, by = "individualID")
region_label <- REGION_LABELS[[example$region]]
p_e <- ggplot(e, aes(value, activity)) +
  geom_point(size = 0.7, colour = COL_REGION[[region_label]], alpha = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, colour = INK, linewidth = PUB_MAX_LINE_WIDTH, se = TRUE, fill = "grey85") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.3, size = PUB_LABEL_SIZE,
           label = sprintf("rho = %.2f, q = %.1g", top_e$rho, top_e$p_adj)) +
  labs(x = example$variable, y = bquote(italic(.(top_e$tf_symbol)) ~ "activity (" * .(region_label) * ", AD)")) +
  theme_pub()
message("e: ", top_e$tf_symbol, " in ", example$region, " vs ", example$variable, ", n = ", nrow(e),
        ", rho = ", round(top_e$rho, 3), ", q = ", signif(top_e$p_adj, 2))


# ---- Figure ---------------------------------------------------------------------------

figure <- (p_a | p_b) / p_c / (p_d | p_e) +
  plot_layout(heights = c(1, 0.9, 1.1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = PUB_TAG_SIZE, face = "bold"))

save_figure(
  figure, list(a = p_a, b = p_b, c = p_c, d = p_d, e = p_e),
  dir = dirname(snakemake@output[["figure"]]), id = "S4", height = 200,
  panel_width = c(a = FIG_WIDTH[["single"]], b = FIG_WIDTH[["single"]], c = FIG_WIDTH[["double"]],
                  d = FIG_WIDTH[["single"]], e = FIG_WIDTH[["single"]]),
  panel_height = c(a = 60, b = 60, c = 55, d = 70, e = 70)
)
message("Saved figure S4 and panels a-e in ", dirname(snakemake@output[["figure"]]))
