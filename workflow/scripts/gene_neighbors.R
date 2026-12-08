# Panel 2d: neighbours of one gene (config modules: example) in the CT network
# and in each AD network of the matched design, in every region.
# One row per region and neighbour: whether it is a neighbour in CT, in how
# many AD networks, and its class:
#   kept   = CT neighbour and AD neighbour in >= min_replicates AD networks
#   lost   = CT neighbour in <= max_replicates_lost AD networks
#   gained = not a CT neighbour, AD neighbour in >= min_replicates AD networks
#   NA     = in between (not drawn)

source(snakemake@input[["utils"]])

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

gene <- snakemake@params[["gene"]]
min_reps <- snakemake@params[["min_replicates"]]
max_lost <- snakemake@params[["max_replicates_lost"]]
files <- unlist(snakemake@input[["networks"]])

neighbors_of <- function(file) {
  edges <- read_network(file)
  unique(c(edges$b[edges$a == gene], edges$a[edges$b == gene]))
}

networks <- tibble(file = files) |>
  mutate(region = basename(dirname(dirname(file))), network = basename(dirname(file)))

table <- networks |>
  group_by(region) |>
  group_modify(\(df, key) {
    ct <- neighbors_of(df$file[df$network == "CT_all"])
    ad <- map(df$file[startsWith(df$network, "AD_")], neighbors_of)
    n_ad <- length(ad)
    reps <- table(unlist(ad))
    all <- union(ct, names(reps))
    tibble(neighbor = all, in_ct = all %in% ct, ad_replicates = as.integer(reps[all]), n_ad = n_ad) |>
      mutate(ad_replicates = coalesce(ad_replicates, 0L))
  }) |>
  ungroup() |>
  mutate(
    gene = gene, .before = 1,
    class = case_when(
      in_ct & ad_replicates >= min_reps ~ "kept",
      in_ct & ad_replicates <= max_lost ~ "lost",
      !in_ct & ad_replicates >= min_reps ~ "gained",
      TRUE ~ NA_character_
    )
  )

vroom_write(table, snakemake@output[[1]])
print(count(table, region, class) |> tidyr::pivot_wider(names_from = class, values_from = n), n = Inf)
