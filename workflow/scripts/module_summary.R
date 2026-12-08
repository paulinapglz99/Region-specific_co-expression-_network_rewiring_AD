# Figure 2b, step 3: one row per tested CT module of every region, with
#   - its label: most significant GO term (module_go.R) and whether q < max_adj_p;
#   - how much it holds together in AD compared with chance. Transfer of a
#     module = cohesion in another network / cohesion where it was found
#     (ct_modules.R). Observed: mean of log(transfer) over the AD networks.
#     Expected: line log(transfer) ~ log(size) fitted on the reference modules
#     (curve halves of the same group), because small modules transfer worse.
#     relative_cohesion = exp(observed - expected): 1 = holds together in AD as
#     well as between two samples of the same group; < 1 = comes apart in AD.
#     p: two-sided, where the residual of the module falls among the residuals
#     of the reference modules. Regions without reference (Mayo): NA, flagged;
#   - rewired genes in the module: the overlap test of analysis 4 (rewired =
#     top fraction by adjusted rewiring of the matched networks, labels shuffled
#     within strata of expression x degree), over the genes of the module that
#     were tested for rewiring.
# BH across all modules of all regions (each test separately).

source(snakemake@input[["de_utils"]])

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

max_adj_p <- snakemake@params[["max_adj_p"]]
n_perm <- snakemake@params[["n_perm"]]
bins <- snakemake@params[["strata"]]
set.seed(snakemake@params[["seed"]])

read_all <- \(files, ...) map(unlist(files), \(f) vroom(f, ...)) |> list_rbind()
membership <- read_all(snakemake@input[["membership"]], col_types = cols(region = "c", gene = "c", module = "c"))
cohesion <- read_all(snakemake@input[["cohesion"]], col_types = cols(region = "c", network = "c", module = "c"))
reference <- read_all(snakemake@input[["reference"]], col_types = cols(region = "c", kind = "c", table = "c",
                                                                        replicate = "c", found_in = "c", module = "c",
                                                                        size = "i", .default = "d"))
go <- read_all(snakemake@input[["go"]], col_types = cols(region = "c", module = "c", term = "c", description = "c"))
genes <- vroom(snakemake@input[["genes"]], col_types = cols(region = "c", gene = "c", .default = "?"))

# Label: top GO term
labels <- go |>
  filter(rank == 1) |>
  transmute(region, module, term, description, term_count = count, term_p_adj = p_adj,
            term_significant = p_adj < max_adj_p)

# Transfer of each CT module to each AD network
found <- cohesion |>
  filter(network == "CT_all") |>
  select(region, module, cohesion_CT = cohesion)
observed <- cohesion |>
  filter(startsWith(network, "AD_")) |>
  inner_join(found, by = c("region", "module")) |>
  group_by(region, module, cohesion_CT) |>
  summarise(cohesion_AD = mean(cohesion), log_transfer = mean(log(cohesion / cohesion_CT)),
            log_transfer_sd = sd(log(cohesion / cohesion_CT)), n_ad = n(), .groups = "drop")

# Line log(transfer) ~ log(size) of one set of reference modules, and where
# each observed module falls
compare_to <- function(ref, obs) {
  fit <- lm(log(ratio) ~ log(size), data = ref)
  null <- residuals(fit)
  obs |>
    mutate(
      expected = unname(predict(fit, newdata = tibble(size = size))),
      residual = log_transfer - expected,
      relative_cohesion = exp(residual),
      cohesion_p = map_dbl(residual, \(r) perm_p(r, null)),
      n_reference = length(null)
    )
}

sizes <- membership |> filter(tested) |> distinct(region, module, size)
observed <- left_join(observed, sizes, by = c("region", "module"))
main_ref <- filter(reference, kind == "reference")
relative <- observed |>
  group_by(region) |>
  group_modify(\(obs, key) {
    ref <- filter(main_ref, region == key$region)
    if (nrow(ref) < 10) {
      return(mutate(obs, expected = NA_real_, residual = NA_real_, relative_cohesion = NA_real_,
                    cohesion_p = NA_real_, n_reference = nrow(ref)))
    }
    compare_to(ref, obs)
  }) |>
  ungroup() |>
  mutate(has_reference = !is.na(relative_cohesion),
         cohesion_p_adj = p.adjust(cohesion_p, "BH")) |>
  select(-size)

# Check: the same with CT halves as reference, where they exist
for (key in unique(reference$region[reference$kind == "reference_check"])) {
  check <- compare_to(filter(reference, kind == "reference_check", region == key),
                      filter(observed, region == key))
  main <- filter(relative, region == key)
  both <- inner_join(select(main, module, main = relative_cohesion),
                     select(check, module, check = relative_cohesion), by = "module")
  message("Check, ", key, ": relative cohesion with the AD-halves reference vs the CT-halves reference")
  print(both, n = Inf)
  message("Spearman rho = ", round(cor(both$main, both$check, method = "spearman"), 3),
          "; modules < 1 with AD reference: ", sum(both$main < 1), ", with CT reference: ", sum(both$check < 1))
}

# Rewired genes in each module (strata as in rewiring_vs_de.R)
tested <- genes |>
  inner_join(filter(membership, tested) |> select(region, gene, module), by = c("region", "gene")) |>
  group_by(region) |>
  add_strata(c("AveExpr", "mean_degree"), bins) |>
  ungroup()
rewired <- tested |>
  group_by(region) |>
  group_modify(\(df, key) {
    map(sort(unique(df$module)), \(m) {
      overlap_test(df$module == m, df$rewired, df$stratum, n_perm) |>
        mutate(module = m, .before = 1)
    }) |> list_rbind()
  }) |>
  ungroup() |>
  rename(n_genes_tested = n_set, n_rewired_region = n_label, n_rewired = n_both,
         expected_rewired = expected_both, rewired_or = odds_ratio, rewired_p = p_perm) |>
  select(-n_universe) |>
  mutate(rewired_p_adj = p.adjust(rewired_p, "BH"))

summary <- sizes |>
  left_join(labels, by = c("region", "module")) |>
  left_join(relative, by = c("region", "module")) |>
  left_join(rewired, by = c("region", "module")) |>
  arrange(region, module)

vroom_write(summary, snakemake@output[[1]])

print(summary |>
        transmute(region, module, size, description = substr(description, 1, 40),
                  term_p_adj = signif(term_p_adj, 2), relative_cohesion = round(relative_cohesion, 3),
                  cohesion_p_adj = signif(cohesion_p_adj, 2), rewired_or = round(rewired_or, 2), rewired_p_adj = signif(rewired_p_adj, 2)),
      n = Inf, width = Inf)
