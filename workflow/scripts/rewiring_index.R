# Reference curve and rewiring index (analyses 1-3).
#   1. J_ref(n): J between two disjoint halves of one group, as a function of n.
#      Model: J(A, B) = a_group + b * n, one line per curve group with a slope b
#      shared by all groups (each group keeps its own level a_group). Fitted by
#      least squares on every replicate of the groups with n >= min_n.
#      Why a line: in the first run (DLPFC AD, n = 60, 100, 140) J grew by the
#      same amount per donor across the range, and a + b * log(n) failed the
#      lack-of-fit test (p = 1e-4). Why a common slope: only DLPFC AD reaches
#      high n; the other groups give their level from fewer, lower n.
#      The log reports two tests: same slope in every group, and lines vs one
#      free mean per table (lack of fit); each needs groups with several n.
#   2. Rewiring index of each AD vs CT pair = J(AD, CT) / J_ref(n). J_ref(n) =
#      line of the region's reference group (config reference_model: its AD
#      group; with several groups, the mean of their lines), at the n of the
#      comparison. Regions without one (Mayo) get no index. extrapolated_by:
#      donors that n lies outside the n measured in a reference group (the
#      largest).
#      Slope sensitivity: a group measured at a single n gives no information
#      on the slope, so its line borrows b (from DLPFC AD). Its J_ref is also
#      computed with a slope slope_sensitivity lower and higher than b, through
#      the same measured point: index_slope_low / index_slope_high. Groups with
#      several n keep their J_ref. The log reports the region order in each case.
#   3. Analysis 2: order of the regions by index in each equal_n replicate,
#      compared with the order of the matched design (1 = most rewiring).
#   4. Analysis 6, prediction registered on 2026-11-06: TCX more rewired than CBE.
#      Registered on the index; Mayo has no index since the J_ref model, so it
#      is tested with the direct J (AD and CT n: TCX 68, CBE 65). Holds if the
#      mean of TCX < that of CBE and the Wilcoxon test of their 10 matched
#      replicates gives p < 0.05.

library(dplyr)
library(purrr)
library(vroom)

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "output")
sink(log_file, type = "message")

min_n <- snakemake@params[["min_n"]] # e.g. 50
slope_change <- snakemake@params[["slope_sensitivity"]] # e.g. 0.2 = slope 20% lower and higher
reference_groups <- map(snakemake@params[["reference"]], unlist) # region -> curve groups, e.g. DLPFC = c("DLPFC_AD", "DLPFC_CT")
equal_n_regions <- unlist(snakemake@params[["equal_n_regions"]])

metrics <- unlist(snakemake@input[["metrics"]]) |>
  map(\(f) vroom(f, col_types = cols(
    design = "c", table = "c", replicate = "c", net_x = "c", net_y = "c", .default = "d"
  ))) |>
  list_rbind()


# ---- 1. Reference curve ---------------------------------------------------------

curve <- metrics |>
  filter(design == "curve") |>
  mutate(group = sub("_n\\d+$", "", table), n = n_x, in_model = n >= min_n)
model_data <- filter(curve, in_model)

missing <- setdiff(unlist(reference_groups), model_data$group)
if (length(missing) > 0) stop("Reference groups without curve tables with n >= ", min_n, ": ", paste(missing, collapse = ", "))

# No intercept term: one coefficient per group (its level a_group) plus the slope
fit <- lm(jaccard ~ 0 + group + n, data = model_data)
slope <- coef(fit)[["n"]]
levels_of <- coef(fit)[paste0("group", sort(unique(model_data$group)))] |>
  set_names(sort(unique(model_data$group)))
j_ref <- \(group, n) unname(levels_of[group] + slope * n) # NA for groups not in the model

model <- model_data |>
  group_by(group) |>
  summarise(
    n_min = min(n), n_max = max(n), n_mean = mean(n), tables = n_distinct(table), replicates = n(),
    .groups = "drop"
  ) |>
  mutate(
    intercept = unname(levels_of[group]),
    se_intercept = unname(summary(fit)$coefficients[paste0("group", group), "Std. Error"]),
    slope = slope,
    se_slope = summary(fit)$coefficients["n", "Std. Error"],
    reference_of = map_chr(group, \(g) paste(names(keep(reference_groups, \(r) g %in% r)), collapse = ","))
  ) |>
  relocate(group, intercept, se_intercept, slope, se_slope)

message("Model: J(A, B) = a_group + b * n, groups with n >= ", min_n, " (", nrow(model_data), " pairs of halves)")
message("  b = ", signif(slope, 4), " per donor (SE ", signif(model$se_slope[[1]], 2), ")")
print(mutate(model, across(where(is.double), \(v) signif(v, 4))), n = Inf, width = Inf)

# Test 1: the same slope in every group (vs one slope per group). Needs groups
# with at least 2 different n
separate <- lm(jaccard ~ 0 + group + group:n, data = model_data)
# Test 2: lines vs one free mean per table (lack of fit). Needs a group with >= 3 n
cells <- lm(jaccard ~ 0 + table, data = model_data)
test_models <- function(small, large, what) {
  if (df.residual(small) == df.residual(large)) {
    message(what, ": not testable with these tables")
    return(invisible())
  }
  a <- anova(small, large)
  message(what, ": F = ", signif(a$F[[2]], 3), ", df = ", a$Df[[2]], ", p = ", signif(a$`Pr(>F)`[[2]], 3))
}
message("")
test_models(fit, separate, "Common slope vs one slope per group")
test_models(fit, cells, "Lines with a common slope vs one mean per table (lack of fit)")

curve <- curve |>
  mutate(j_ref = j_ref(group, n)) |>
  select(table, group, in_model, replicate, n, jaccard, j_ref)

message("\nMean J(A, B) per curve table vs the line of its group:")
print(
  curve |>
    group_by(table, in_model, n) |>
    summarise(mean_J = mean(jaccard), j_ref = first(j_ref), .groups = "drop") |>
    mutate(across(c(mean_J, j_ref), \(v) round(v, 4))),
  n = Inf
)


# ---- 2. Rewiring index ------------------------------------------------------------

# J_ref of a group with its slope multiplied by (1 + change), through the
# group's mean point (where its least-squares line passes). Only for groups
# measured at a single n: the others keep their line
j_ref_slope <- function(groups, n, change) {
  g <- model[match(groups, model$group), ]
  shift <- if_else(g$tables == 1, change * slope * (n - g$n_mean), 0)
  j_ref(groups, n) + shift
}

# Per region and n: mean of the lines of its reference groups, the same with
# the slope lower and higher, and how far n lies outside the n measured in them
reference_at <- function(region, n) {
  groups <- reference_groups[[region]]
  if (is.null(groups)) {
    return(tibble(
      reference_group = NA_character_, j_ref = NA_real_, j_ref_slope_low = NA_real_,
      j_ref_slope_high = NA_real_, extrapolated_by = NA_real_
    ))
  }
  range <- filter(model, group %in% groups)
  tibble(
    reference_group = paste(groups, collapse = ","),
    j_ref = mean(j_ref(groups, n)),
    j_ref_slope_low = mean(j_ref_slope(groups, n, -slope_change)),
    j_ref_slope_high = mean(j_ref_slope(groups, n, slope_change)),
    extrapolated_by = max(pmax(0, n - range$n_max, range$n_min - n))
  )
}
index <- metrics |>
  filter(design != "curve") |>
  rename(region = table) |>
  mutate(n = n_x)
index <- index |>
  bind_cols(map2(index$region, index$n, reference_at) |> list_rbind()) |> # NA: no index (Mayo)
  mutate(
    index = jaccard / j_ref,
    index_slope_low = jaccard / j_ref_slope_low,
    index_slope_high = jaccard / j_ref_slope_high
  )

message("\nMean rewiring index per design and region:")
print(
  index |>
    group_by(design, region, reference_group, n, extrapolated_by) |>
    summarise(mean_J = mean(jaccard), j_ref = first(j_ref), mean_index = mean(index), sd_index = sd(index), .groups = "drop") |>
    mutate(across(c(mean_J, j_ref, mean_index, sd_index), \(v) round(v, 3))),
  n = Inf, width = Inf
)

message(
  "\nSlope sensitivity: mean index with the slope of single-n groups ",
  100 * slope_change, "% lower / higher than b (", paste(filter(model, tables == 1)$group, collapse = ", "), ")"
)
sensitivity <- index |>
  filter(!is.na(index)) |>
  group_by(design, region, n, extrapolated_by) |>
  summarise(across(c(index, index_slope_low, index_slope_high), mean), .groups = "drop")
print(mutate(sensitivity, across(starts_with("index"), \(v) round(v, 3))), n = Inf, width = Inf)
for (d in unique(sensitivity$design)) {
  for (m in c("index", "index_slope_low", "index_slope_high")) {
    s <- filter(sensitivity, design == d)
    message("  ", d, ", ", m, ": ", paste(s$region[order(s[[m]])], collapse = " > "), " (most rewired first)")
  }
}


# ---- 3. Region order (analysis 2) ------------------------------------------

# Order of the matched design: lowest mean index first (most rewiring)
reference <- index |>
  filter(design == "matched", region %in% equal_n_regions) |>
  group_by(region) |>
  summarise(index = mean(index)) |>
  arrange(index) |>
  pull(region)

region_order <- index |>
  filter(design == "equal_n") |>
  arrange(replicate, index) |>
  summarise(
    order = paste(region, collapse = " > "),
    kendall_tau = cor(seq_along(reference), match(reference, region), method = "kendall"),
    .by = replicate
  ) |>
  mutate(
    reference_order = paste(reference, collapse = " > "),
    same_order = order == reference_order
  )

message("\nOrder of the matched design: ", paste(reference, collapse = " > "))
message(
  "equal_n replicates with the same order: ", sum(region_order$same_order), " of ", nrow(region_order),
  " | mean Kendall tau: ", round(mean(region_order$kendall_tau), 3)
)


# ---- 4. Registered prediction (analysis 6) ---------------------------------

more <- snakemake@params[["more_rewired"]] # TCX
less <- snakemake@params[["less_rewired"]] # CBE
max_p <- snakemake@params[["max_p"]]

# The index only where both regions have one (not Mayo since the J_ref model)
pair <- filter(index, design == "matched", region %in% c(more, less))
metrics_tested <- keep(c("index", "jaccard"), \(m) !anyNA(pair[[m]]))
message("\nMetrics for the prediction: ", paste(metrics_tested, collapse = ", "))

prediction <- metrics_tested |>
  map(\(metric) {
    x <- index[[metric]][index$design == "matched" & index$region == more]
    y <- index[[metric]][index$design == "matched" & index$region == less]
    test <- wilcox.test(x, y, exact = FALSE)
    tibble(
      metric = metric,
      more_rewired = more, less_rewired = less,
      mean_more = mean(x), mean_less = mean(y),
      n_more = length(x), n_less = length(y),
      wilcoxon_W = unname(test$statistic), p = test$p.value,
      # Lower index (or J) = AD and CT less alike = more rewiring
      holds = mean(x) < mean(y) & test$p.value < max_p
    )
  }) |>
  list_rbind()

message("\nRegistered prediction (", more, " more rewired than ", less, "):")
print(mutate(prediction, across(where(is.double), \(v) signif(v, 3))), width = Inf)

vroom_write(index, snakemake@output[["index"]])
vroom_write(curve, snakemake@output[["curve"]])
vroom_write(model, snakemake@output[["model"]])
vroom_write(region_order, snakemake@output[["order"]])
vroom_write(prediction, snakemake@output[["prediction"]])
