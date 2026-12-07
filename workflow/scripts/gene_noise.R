# Analysis 4: gene-level noise of one region.
#   noise_change = 1 - Jaccard of a gene's neighbors in the two disjoint halves
#   (A, B) of a curve table, mean over its replicates. The halves have the same
#   diagnosis and no donor in common, so this is how much the neighbors of the
#   gene change by sampling alone. rewiring_vs_de.R corrects the rewiring for it.
# Genes with no neighbor in either half of a replicate are NA for that replicate.

source(snakemake@input[["network_utils"]])
library(tidyr)

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

region <- snakemake@wildcards[["region"]]
files <- unlist(snakemake@input[["networks"]])
names(files) <- basename(dirname(files)) # rep01_A, rep01_B, ...

# Each edge seen from both ends: one row per gene and neighbor
neighbor_table <- function(edges) {
  bind_rows(transmute(edges, gene = a, neighbor = b), transmute(edges, gene = b, neighbor = a))
}

noise_one <- function(rep) {
  a <- neighbor_table(read_network(files[[paste0(rep, "_A")]]))
  b <- neighbor_table(read_network(files[[paste0(rep, "_B")]]))
  shared <- inner_join(a, b, by = c("gene", "neighbor")) |> count(gene, name = "shared")
  full_join(count(a, gene, name = "degree_a"), count(b, gene, name = "degree_b"), by = "gene") |>
    left_join(shared, by = "gene") |>
    replace_na(list(degree_a = 0L, degree_b = 0L, shared = 0L)) |>
    mutate(replicate = rep, change = 1 - shared / (degree_a + degree_b - shared))
}

reps <- unique(sub("_[AB]$", "", names(files)))
noise <- map(reps, noise_one) |>
  list_rbind() |>
  summarise(
    noise_change = mean(change),
    noise_degree = mean((degree_a + degree_b) / 2),
    noise_replicates = n(),
    .by = gene
  )

vroom_write(noise, snakemake@output[[1]])

message(
  region, ": noise from ", snakemake@params[["table"]], " (", length(reps), " pairs of halves) | ",
  nrow(noise), " genes | mean noise_change ", round(mean(noise$noise_change), 3)
)
