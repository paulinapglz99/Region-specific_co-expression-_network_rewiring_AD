# Figure 2b, step 1: CT modules of one region, how much they hold together in
# AD, and how much modules hold together between two networks of the same group
# (reference). Uses only existing networks.
#
# Module: Leiden community (same settings as the NMI of Figure 1) with at least
# min_size genes. Cohesion of a module in a network: among the edges of that
# network that touch a gene of the module, the fraction with both ends in the
# module. It is measured on the genes of the module that have edges there, so
# it does not depend on how many edges the network has.
#
# A module is always most cohesive in the network where it was found, so what
# is compared is the transfer: cohesion in another network / cohesion in the
# network where the module was found.
#   observed:  modules of CT_all -> each AD_rep of the matched design
#   reference: modules of curve half A -> half B, and B -> A, for every
#              replicate of the region's curve table (two networks of the same
#              group, no donor in common: no biological difference)
#   check:     the same with the CT halves, where they exist (only in the log
#              of module_summary)

source(snakemake@input[["utils"]])
library(parallel)

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

region <- snakemake@wildcards[["region"]]
min_size <- snakemake@params[["min_size"]]
resolution <- snakemake@params[["resolution"]]
seed <- snakemake@params[["seed"]]
tables <- unlist(snakemake@params[["tables"]]) # kind -> curve table (may be empty)
cores <- snakemake@threads

# Modules of one network, named M01, M02... from the largest
find_modules <- function(edges) {
  membership <- leiden_communities(edges, resolution, seed) |>
    add_count(community, name = "size")
  names_by_size <- membership |>
    distinct(community, size) |>
    arrange(desc(size), community) |>
    mutate(module = sprintf("M%02d", row_number()))
  membership |>
    left_join(names_by_size, by = c("community", "size")) |>
    transmute(gene, module, size, tested = size >= min_size)
}

# Cohesion of every tested module of `membership` in one network
cohesion <- function(edges, membership) {
  tested <- filter(membership, tested) |> select(gene, module)
  ends <- edges |>
    left_join(rename(tested, a = gene, module_a = module), by = "a") |>
    left_join(rename(tested, b = gene, module_b = module), by = "b")
  inside <- !is.na(ends$module_a) & !is.na(ends$module_b) & ends$module_a == ends$module_b
  bind_rows(
    tibble(module = ends$module_a, inside = inside),
    tibble(module = ends$module_b, inside = inside)
  ) |>
    filter(!is.na(module)) |>
    group_by(module) |>
    summarise(edges = n(), cohesion = mean(inside), .groups = "drop")
}


# ---- Observed: CT_all modules in each AD network ------------------------------

files <- unlist(snakemake@input[["networks"]])
networks <- set_names(mclapply(files, read_network, mc.cores = cores), basename(dirname(files)))
stopifnot("CT_all" %in% names(networks))

membership <- find_modules(networks$CT_all) |> mutate(region = region, .before = 1)
observed <- networks |>
  map(\(edges) cohesion(edges, membership)) |>
  list_rbind(names_to = "network") |>
  mutate(region = region, .before = 1)


# ---- Reference (and check): modules of one curve half in the other -------------

ref_files <- unlist(snakemake@input[["reference"]])
reference <- tibble(region = character(), kind = character(), table = character(), replicate = character(),
                    found_in = character(), module = character(), size = integer(),
                    cohesion_found = double(), cohesion_other = double(), ratio = double())
if (length(ref_files) > 0) {
  halves <- tibble(file = ref_files) |>
    mutate(
      table = basename(dirname(dirname(file))),
      half_name = basename(dirname(file)), # rep01_A
      replicate = sub("_[AB]$", "", half_name),
      half = sub(".*_", "", half_name),
      kind = names(tables)[match(table, tables)]
    )
  half_networks <- set_names(mclapply(halves$file, read_network, mc.cores = cores), halves$file)

  pairs <- halves |>
    select(kind, table, replicate, half, file) |>
    tidyr::pivot_wider(names_from = half, values_from = file) |>
    tidyr::crossing(found_in = c("A", "B"))
  transfer <- function(kind, table, replicate, A, B, found_in) {
    found <- half_networks[[if (found_in == "A") A else B]]
    other <- half_networks[[if (found_in == "A") B else A]]
    mods <- find_modules(found)
    sizes <- filter(mods, tested) |> distinct(module, size)
    inner_join(
      cohesion(found, mods) |> select(module, cohesion_found = cohesion),
      cohesion(other, mods) |> select(module, cohesion_other = cohesion),
      by = "module"
    ) |>
      left_join(sizes, by = "module") |>
      mutate(region = region, kind = kind, table = table, replicate = replicate, found_in = found_in,
             ratio = cohesion_other / cohesion_found)
  }
  reference <- mclapply(seq_len(nrow(pairs)), \(i) do.call(transfer, as.list(pairs[i, ])), mc.cores = cores) |>
    list_rbind() |>
    select(region, kind, table, replicate, found_in, module, size, cohesion_found, cohesion_other, ratio)
}

vroom_write(membership, snakemake@output[["membership"]])
vroom_write(observed, snakemake@output[["cohesion"]])
vroom_write(reference, snakemake@output[["reference"]])

tested <- filter(membership, tested)
message(region, ": ", n_distinct(membership$module), " modules in CT_all, ", n_distinct(tested$module),
        " with >= ", min_size, " genes (", nrow(tested), " of ", nrow(membership), " genes)")
message("Reference modules per curve table: ")
print(count(reference, kind, table))
print(reference |> group_by(kind, table) |>
        summarise(median_ratio = median(ratio), q05 = quantile(ratio, 0.05), q95 = quantile(ratio, 0.95),
                  .groups = "drop"))
