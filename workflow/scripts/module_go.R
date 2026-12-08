# Figure 2b, step 2: GO over-representation of each CT module of one region.
# Universe = every gene of the CT_A network, so a term is enriched compared with
# the genes that could have been in the module. BH correction within module
# (enrichGO). Writes the terms with p_adj < max_adj_p and, for modules without
# any, their most significant term, so every tested module gets a label.

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
})
# Attached after clusterProfiler: its dependencies mask dplyr's verbs (rename, filter...)
library(dplyr)
library(purrr)
library(vroom)

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

max_adj_p <- snakemake@params[["max_adj_p"]]
membership <- vroom(snakemake@input[["membership"]], col_types = cols(region = "c", gene = "c", module = "c"))
universe <- membership$gene
modules <- sort(unique(membership$module[membership$tested]))

enrich_module <- function(module) {
  result <- enrichGO(
    gene = membership$gene[membership$module == module],
    universe = universe,
    OrgDb = org.Hs.eg.db,
    keyType = "ENSEMBL",
    ont = snakemake@params[["ontology"]],
    minGSSize = snakemake@params[["min_size"]],
    maxGSSize = snakemake@params[["max_size"]],
    pvalueCutoff = 1, # keep every tested term; the filter is below
    qvalueCutoff = 1
  )
  if (is.null(result) || nrow(as.data.frame(result)) == 0) {
    return(NULL)
  }
  as_tibble(as.data.frame(result)) |>
    dplyr::arrange(p.adjust, pvalue) |>
    dplyr::filter(row_number() == 1 | p.adjust < max_adj_p) |>
    dplyr::transmute(module = module, rank = row_number(), term = ID, description = Description,
                     gene_ratio = GeneRatio, bg_ratio = BgRatio, count = Count, p = pvalue, p_adj = p.adjust)
}

go <- map(modules, enrich_module) |>
  list_rbind()
if (nrow(go) == 0) {
  go <- tibble(module = character(), rank = integer(), term = character(), description = character(),
               gene_ratio = character(), bg_ratio = character(), count = integer(), p = double(), p_adj = double())
}
go <- mutate(go, region = unique(membership$region), .before = 1)

vroom_write(go, snakemake@output[[1]])

message("Top term of each tested module:")
print(dplyr::filter(go, rank == 1) |> dplyr::select(module, description, count, p_adj), n = Inf, width = Inf)
