# Figure 3, step 2 (all regions):
#   tf_rewiring: are TFs over-represented among the rewired genes? Overlap test
#     of analysis 4 (labels shuffled within strata of expression x degree) over
#     the genes tested for rewiring, for the rewired and the robust rewired genes.
#   regulators: one row per TF x region with its msVIPER activity change (NES),
#     its own DE (Sage's tables) and its rewiring.
#   tf_modules: for the TFs with changed activity, how their targets fall in the
#     CT modules of Figure 2 (Fisher test, universe = genes of the CT network).
#   tf_clinical: within AD, Spearman rho between the VIPER activity of each
#     sample and the severity of its donor (config regulators: clinical).
# BH: within region (msVIPER, already in the input), across regions (tf_rewiring,
# tf_modules) and within region x variable (tf_clinical).

source(snakemake@input[["de_utils"]])

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

study_of <- unlist(snakemake@params[["study_of"]])
max_adj_p <- snakemake@params[["max_adj_p"]]
clinical_config <- snakemake@params[["clinical"]]
set.seed(snakemake@params[["seed"]])

read_all <- \(files, ...) map(unlist(files), \(f) vroom(f, ...)) |> list_rbind()

tf_db <- vroom(snakemake@input[["tfs"]], delim = ",", col_types = cols(.default = "c")) |>
  filter(`Is TF?` == "Yes") |>
  transmute(tf = `Ensembl ID`, tf_symbol = `HGNC symbol`, dbd = DBD)
genes <- vroom(snakemake@input[["genes"]], col_types = cols(region = "c", gene = "c", symbol = "c", .default = "?"))
msviper <- read_all(snakemake@input[["msviper"]], col_types = cols(region = "c", tf = "c", .default = "d"))
regulons <- read_all(snakemake@input[["regulons"]], col_types = cols(region = "c", tf = "c", target = "c", .default = "d"))


# ---- a. TFs among the rewired genes ------------------------------------------

tested <- genes |>
  mutate(is_tf = gene %in% tf_db$tf) |>
  group_by(region) |>
  add_strata(c("AveExpr", "mean_degree"), snakemake@params[["strata"]]) |>
  ungroup()
tf_rewiring <- tested |>
  group_by(region) |>
  group_modify(\(df, key) {
    bind_rows(
      overlap_test(df$is_tf, df$rewired, df$stratum, snakemake@params[["n_perm"]]) |> mutate(label = "rewired"),
      overlap_test(df$is_tf, df$robust_rewired, df$stratum, snakemake@params[["n_perm"]]) |> mutate(label = "robust rewired")
    )
  }) |>
  ungroup() |>
  mutate(p_adj = p.adjust(p_perm, "BH"), .by = label) |>
  relocate(label, .after = region)


# ---- b, c. TF table: activity, DE, rewiring -----------------------------------

de <- map(names(study_of), \(r) {
  read_de(de_file_of(unlist(snakemake@input[["de"]]), study_of[[r]]), r,
          snakemake@params[["de_max_adj_p"]], snakemake@params[["fold_change"]]) |>
    transmute(region = r, tf = gene, logFC, de_adj_p = adj_p, is_de, de_class)
}) |> list_rbind()

regulators <- msviper |>
  left_join(tf_db, by = "tf") |>
  left_join(de, by = c("region", "tf")) |>
  left_join(genes |> select(region, tf = gene, rewiring_adj, rewired, robust_rewired), by = c("region", "tf")) |>
  mutate(study = study_of[region], active = p_adj < max_adj_p,
         direction = case_when(!active ~ "no change", nes > 0 ~ "up", TRUE ~ "down")) |>
  # Regions where the TF changes activity in the same direction
  mutate(n_regions_up = sum(direction == "up"), n_regions_down = sum(direction == "down"), .by = tf) |>
  relocate(study, .after = region) |>
  relocate(tf_symbol, .after = tf) |>
  arrange(region, p)


# ---- d. Targets of the active TFs in the CT modules -------------------------------

membership <- read_all(snakemake@input[["membership"]], col_types = cols(region = "c", gene = "c", module = "c"))
module_labels <- vroom(snakemake@input[["modules"]], col_types = cols(region = "c", module = "c", description = "c")) |>
  select(region, module, description, relative_cohesion, rewired_or, rewired_p_adj)

active <- filter(regulators, active) |> distinct(region, tf)
tf_modules <- if (nrow(active) == 0) tibble() else active |>
  group_by(region) |>
  group_modify(\(tfs, key) {
    mem <- filter(membership, region == key$region)
    modules <- sort(unique(mem$module[mem$tested]))
    reg <- filter(regulons, region == key$region)
    map(tfs$tf, \(t) {
      universe <- setdiff(mem$gene, t)
      is_target <- universe %in% reg$target[reg$tf == t]
      module_of <- mem$module[match(universe, mem$gene)]
      map(modules, \(m) {
        in_module <- module_of == m
        test <- fisher.test(table(factor(is_target, c(FALSE, TRUE)), factor(in_module, c(FALSE, TRUE))))
        tibble(tf = t, module = m, n_targets = sum(is_target), module_size = sum(in_module),
               n_in_module = sum(is_target & in_module), fraction = sum(is_target & in_module) / sum(is_target),
               odds_ratio = unname(test$estimate), p = test$p.value)
      }) |> list_rbind()
    }) |> list_rbind()
  }) |>
  ungroup()
if (nrow(tf_modules) == 0) { # no TF with changed activity
  tf_modules <- tibble(region = character(), tf = character(), module = character(), n_targets = integer(),
                       module_size = integer(), n_in_module = integer(), fraction = double(),
                       odds_ratio = double(), p = double())
}
tf_modules <- tf_modules |>
  mutate(p_adj = p.adjust(p, "BH")) |>
  left_join(select(tf_db, tf, tf_symbol), by = "tf") |>
  left_join(module_labels, by = c("region", "module")) |>
  relocate(tf_symbol, .after = tf)


# ---- e. Activity vs severity within AD ------------------------------------------

samples <- read_all(snakemake@input[["samples"]], col_types = cols(specimenID = "c", individualID = "c", .default = "?"),
                    id = "file") |>
  mutate(region = sub("_AD\\.tsv$", "", basename(file))) |>
  select(region, specimenID, individualID)
clinical <- imap(clinical_config, \(cfg, study) {
  vars <- unlist(cfg$variables)
  vroom(cfg$file, delim = ",", col_types = cols(.default = "c")) |>
    select(individualID, all_of(vars)) |>
    mutate(across(-individualID, \(x) suppressWarnings(as.numeric(x)))) |>
    # Clinical values are per donor: first non-missing value of each
    summarise(across(everything(), \(x) x[!is.na(x)][1]), .by = individualID) |>
    tidyr::pivot_longer(-individualID, names_to = "variable", values_to = "value") |>
    mutate(study = study)
}) |> list_rbind()

activity <- read_all(snakemake@input[["activity"]], col_types = cols(region = "c", diagnosis = "c", tf = "c",
                                                                     specimenID = "c", activity = "d")) |>
  filter(diagnosis == "AD", tf %in% msviper$tf) |>
  inner_join(samples, by = c("region", "specimenID")) |>
  mutate(study = study_of[region])
tf_clinical <- activity |>
  inner_join(clinical, by = c("study", "individualID"), relationship = "many-to-many") |>
  filter(!is.na(value)) |>
  summarise(n = n(), rho = suppressWarnings(cor(activity, value, method = "spearman")),
            p = suppressWarnings(cor.test(activity, value, method = "spearman", exact = FALSE)$p.value),
            .by = c(region, study, variable, tf)) |>
  mutate(p_adj = p.adjust(p, "BH"), .by = c(region, variable)) |>
  left_join(select(tf_db, tf, tf_symbol), by = "tf") |>
  relocate(tf_symbol, .after = tf) |>
  arrange(region, variable, p)


vroom_write(tf_rewiring, snakemake@output[["tf_rewiring"]])
vroom_write(regulators, snakemake@output[["regulators"]])
vroom_write(tf_modules, snakemake@output[["tf_modules"]])
vroom_write(tf_clinical, snakemake@output[["clinical"]])

message("a. TFs among the rewired genes:")
print(select(tf_rewiring, region, label, n_set, n_both, expected_both, odds_ratio, p_perm, p_adj), n = Inf)
message("b. TFs with changed activity (BH < ", max_adj_p, "):")
print(count(regulators, region, direction) |> tidyr::pivot_wider(names_from = direction, values_from = n), n = Inf)
message("c. Active TFs that are DE / rewired:")
print(filter(regulators, active) |> summarise(active = n(), de = sum(is_de, na.rm = TRUE),
                                              rewired = sum(rewired, na.rm = TRUE), .by = region))
message("d. Active TF x module pairs with BH < 0.05: ", sum(tf_modules$p_adj < 0.05))
message("e. TF x variable with BH < 0.05 within AD:")
print(filter(tf_clinical, p_adj < 0.05) |> count(region, variable), n = Inf)
