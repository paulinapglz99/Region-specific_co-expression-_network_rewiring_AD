# Figure 3, step 1 (one region): which TFs change the activity of their program
# of targets in AD.
#
# Regulon of a TF: its neighbours in the CT_all network (the normal program).
#   mode       = Spearman rho TF-target in the CT samples (+ activated, - repressed)
#   likelihood = MI of the edge / largest MI of the TF
# msVIPER: signature AD vs CT (all samples of the region; t test -> signed z),
#   null = the same signature with the sample labels shuffled n_perm times.
#   NES > 0: the targets move in AD as if the TF were more active.
# VIPER activity of every sample (AD and CT), on the expression scaled to the CT
#   samples (z = (x - mean CT) / sd CT): used for activity vs severity.

suppressPackageStartupMessages(library(viper))
library(dplyr)
library(purrr)
library(tibble)
library(vroom)

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

region <- snakemake@wildcards[["region"]]
min_regulon <- snakemake@params[["min_regulon"]]
n_perm <- snakemake@params[["n_perm"]]
seed <- snakemake@params[["seed"]]
cores <- snakemake@threads

read_matrix <- function(file) {
  df <- vroom(file, col_types = cols(feature = "c", .default = "d"))
  m <- as.matrix(df[, -1])
  rownames(m) <- df$feature
  m
}
expr_ad <- read_matrix(snakemake@input[["expression_ad"]])
expr_ct <- read_matrix(snakemake@input[["expression_ct"]])
stopifnot(identical(rownames(expr_ad), rownames(expr_ct)))

tfs <- vroom(snakemake@input[["tfs"]], delim = ",", col_types = cols(.default = "c")) |>
  filter(`Is TF?` == "Yes") |>
  pull(`Ensembl ID`)

# Undirected edges (the same pair can be reported A->B and B->A: largest MI),
# then one row per TF end
edges <- vroom(snakemake@input[["network"]], col_types = cols(Regulator = "c", Target = "c", .default = "d")) |>
  transmute(a = pmin(Regulator, Target), b = pmax(Regulator, Target), mi = MI) |>
  summarise(mi = max(mi), .by = c(a, b))
tf_edges <- bind_rows(
  transmute(edges, tf = a, target = b, mi),
  transmute(edges, tf = b, target = a, mi)
) |>
  filter(tf %in% tfs, tf %in% rownames(expr_ct), target %in% rownames(expr_ct))

# Spearman rho of each TF-target pair in the CT samples: Pearson on row ranks
ranks <- t(apply(expr_ct, 1, rank))
ranks <- (ranks - rowMeans(ranks)) / apply(ranks, 1, sd)
tf_edges$rho <- rowSums(ranks[tf_edges$tf, , drop = FALSE] * ranks[tf_edges$target, , drop = FALSE]) / (ncol(ranks) - 1)

regulons <- tf_edges |>
  mutate(likelihood = mi / max(mi), .by = tf)
regulon <- regulons |>
  split(regulons$tf) |>
  map(\(r) list(tfmode = set_names(r$rho, r$target), likelihood = r$likelihood))
class(regulon) <- "regulon"
message(region, ": ", length(regulon), " TFs with edges; ",
        sum(lengths(map(regulon, "likelihood")) >= min_regulon), " with >= ", min_regulon, " targets")

# Signature and null (signed z of the t test AD vs CT)
signed_z <- function(t) qnorm(t$p.value / 2, lower.tail = FALSE) * sign(t$statistic)
signature <- signed_z(rowTtest(expr_ad, expr_ct))[, 1]
null <- ttestNull(expr_ad, expr_ct, per = n_perm, repos = TRUE, seed = seed, cores = cores, verbose = FALSE)

mrs <- msviper(signature, regulon, null, minsize = min_regulon, cores = cores, verbose = FALSE)
result <- tibble(
  region = region,
  tf = names(mrs$es$nes),
  regulon_size = unname(mrs$es$size[names(mrs$es$nes)]),
  nes = unname(mrs$es$nes),
  p = unname(mrs$es$p.value[names(mrs$es$nes)])
) |>
  mutate(p_adj = p.adjust(p, "BH")) |>
  arrange(p)

# Activity of every sample, expression scaled to CT
center <- rowMeans(expr_ct)
spread <- apply(expr_ct, 1, sd)
keep <- spread > 0
scaled <- (cbind(expr_ad, expr_ct)[keep, ] - center[keep]) / spread[keep]
activity <- viper(scaled, regulon, method = "none", minsize = min_regulon, cores = cores, verbose = FALSE)
activity <- as_tibble(activity, rownames = "tf") |>
  tidyr::pivot_longer(-tf, names_to = "specimenID", values_to = "activity") |>
  mutate(region = region, diagnosis = if_else(specimenID %in% colnames(expr_ad), "AD", "CT"), .before = 1)

vroom_write(mutate(regulons, region = region, .before = 1), snakemake@output[["regulons"]])
vroom_write(result, snakemake@output[["msviper"]])
vroom_write(activity, snakemake@output[["activity"]])

message("TFs tested: ", nrow(result), "; BH < 0.05: ", sum(result$p_adj < 0.05),
        " (", sum(result$p_adj < 0.05 & result$nes > 0), " up, ", sum(result$p_adj < 0.05 & result$nes < 0), " down)")
print(head(result, 20))
