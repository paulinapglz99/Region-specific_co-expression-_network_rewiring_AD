# Didactic diagram of analyses 1, 2 and 3 (docs/experimental_design.md),
# to explain the design to people outside the project.
#
# Not part of the Snakemake workflow: run it by hand, from the repository root,
# with the plots environment (workflow/envs/plots_r.yaml):
#   Rscript workflow/scripts/analyses_1_3_explainer_plot.R
#
# Output: docs/figures/analyses_1_3_explainer.pdf and .jpeg, or the path given
# as first argument (without extension), e.g. to test a render elsewhere.
# Labels are in Spanish. The small charts use the results of the full run
# (results/metrics/): J of analysis 1 (matched), the reference model
# (J(A, B) = a_group + b * n, common slope) and the region order of equal_n.
# Sections, top to bottom: 1 matched, 2 reference J (curve; the denominator of
# the index of 1), 3 equal_n (robustness).

library(dplyr)
library(purrr)
library(tibble)
source("workflow/scripts/R/theme_pub.R")

args <- commandArgs(trailingOnly = TRUE)
out_file <- if (length(args) > 0) args[[1]] else "docs/figures/analyses_1_3_explainer"
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)

WIDTH <- FIG_WIDTH[["double"]] # 183 mm
HEIGHT <- 302

# Bottom and height of each panel (mm). Order from the top: a (1, matched),
# c (2, reference J: the denominator of the index of 1), b (3, equal_n: robustness)
PANEL_H <- c(a = 80, b = 80, c = 136)
PANEL_Y <- c(a = 222, c = 84, b = 2)

COL_CT <- COL_DX[["CT"]]
COL_AD <- COL_DX[["AD"]]
COL_HALF <- c(A = NPG[["cyan"]], B = NPG[["tan"]])
FADED <- "grey85"


# ---- Results -------------------------------------------------------------------

read_tsv_base <- \(f) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
label_of <- \(code) unname(REGION_LABELS[code])

index <- read_tsv_base("results/metrics/rewiring_index.tsv") |>
  mutate(region = label_of(region))
region_order <- read_tsv_base("results/metrics/region_order.tsv")
ref_curve <- read_tsv_base("results/metrics/reference_curve.tsv")
ref_model <- read_tsv_base("results/metrics/reference_model.tsv")

# Analysis 1 in ROSMAP: mean J, J_ref and index per region, with the slope sensitivity
matched_rosmap <- index |>
  filter(design == "matched", !is.na(index)) |>
  group_by(region, reference_group) |>
  summarise(
    n = first(n), j = mean(jaccard), j_ref = first(j_ref), index = mean(index),
    index_low = mean(index_slope_low), index_high = mean(index_slope_high), .groups = "drop"
  ) |>
  arrange(index) # most rewired first


# ---- Drawing helpers -----------------------------------------------------------
# Every helper adds rows to one of these layers; all coordinates are in mm.

layers <- list(text = list(), rect = list(), seg = list(), poly = list(), point = list())
add <- function(type, df) layers[[type]] <<- c(layers[[type]], list(df))

label <- function(x, y, text, size = 6.5, face = "plain", colour = INK,
                  hjust = 0, vjust = 0.5, angle = 0) {
  add("text", tibble(x, y, text = as.character(text), size = size / .pt, face, colour, hjust, vjust, angle))
}

box <- function(xmin, xmax, ymin, ymax, fill = NA, colour = "grey70", linetype = "solid") {
  add("rect", tibble(xmin, xmax, ymin, ymax, fill, colour, linetype))
}

line <- function(x, y, xend, yend, colour = INK_SECONDARY, head = TRUE,
                 linetype = "solid", linewidth = 0.45) {
  add("seg", tibble(x, y, xend, yend, colour, head, linetype, linewidth))
}

dot <- function(x, y, colour, size = 1.6, shape = 16, fill = "white") {
  add("point", tibble(x, y, colour, size, shape, fill))
}

# One person: round head and half-ellipse body. (x, y) = bottom center; h = height
person <- function(id, x, y, h, fill) {
  t <- seq(0, 2 * pi, length.out = 30)
  b <- seq(0, pi, length.out = 20)
  bind_rows(
    tibble(x = x + 0.2 * h * cos(t), y = y + 0.72 * h + 0.2 * h * sin(t), group = paste(id, "head")),
    tibble(x = x + 0.34 * h * cos(b), y = y + 0.48 * h * sin(b), group = paste(id, "body"))
  ) |>
    mutate(fill = fill, alpha = 1)
}

# A grid of people. `fills` = one color for all, or one color per person
crowd <- function(id, x0, y0, ncol, nrow, fills, step = 4.2, h = 5) {
  k <- ncol * nrow
  fills <- rep_len(fills, k)
  people <- tibble(i = seq_len(k)) |>
    mutate(x = x0 + ((i - 1) %% ncol) * step, y = y0 + ((i - 1) %/% ncol) * (h + 1.6))
  add("poly", pmap(list(people$i, people$x, people$y, fills), \(i, x, y, f) person(paste(id, i), x, y, h, f)) |>
    list_rbind())
}

# A small network: 7 genes in a ring + 1 in the center; `edges` = pairs of gene numbers
network <- function(x0, y0, r, edges, colour) {
  angle <- seq(90, 90 + 360, length.out = 8)[1:7] * pi / 180
  radius <- r * c(1, 0.8, 1, 0.85, 1, 0.8, 0.95)
  nodes <- tibble(x = c(x0 + radius * cos(angle), x0), y = c(y0 + radius * sin(angle), y0))
  line(
    nodes$x[edges[, 1]], nodes$y[edges[, 1]], nodes$x[edges[, 2]], nodes$y[edges[, 2]],
    colour = colour, head = FALSE, linewidth = 0.4
  )
  dot(nodes$x, nodes$y, colour = colour, size = 1.4)
}

circle <- function(id, x0, y0, r, fill, alpha = 0.35) {
  t <- seq(0, 2 * pi, length.out = 60)
  add("poly", tibble(x = x0 + r * cos(t), y = y0 + r * sin(t), group = id, fill = fill, alpha = alpha))
}

# Two overlapping circles: the shared part are the shared edges
venn <- function(id, x0, y0, r, fills) {
  circle(paste(id, 1), x0 - 0.55 * r, y0, r, fills[[1]])
  circle(paste(id, 2), x0 + 0.55 * r, y0, r, fills[[2]])
}

title <- function(y0, number, text, question, top = y0 + 80) {
  label(2, top - 3, paste0(number, " · ", text), size = 8.5, face = "bold")
  label(2, top - 7.5, question, size = 6.5, colour = INK_SECONDARY)
}

# Edges of the example networks: CT and AD share 5 of 13 edges;
# halves A and B share 8 of 10 (same group, different people)
EDGES_CT <- rbind(c(8, 1), c(8, 3), c(8, 5), c(1, 2), c(3, 4), c(5, 6), c(6, 7), c(2, 3), c(7, 1))
EDGES_AD <- rbind(c(8, 1), c(8, 3), c(1, 2), c(3, 4), c(4, 5), c(8, 6), c(2, 7), c(5, 7), c(6, 7))
EDGES_A <- EDGES_CT
EDGES_B <- rbind(c(8, 1), c(8, 3), c(8, 5), c(1, 2), c(3, 4), c(5, 6), c(2, 3), c(7, 1), c(4, 5))


# ---- Panel a: analysis 1 -------------------------------------------------------

y0 <- PANEL_Y[["a"]]
title(y0, "1", "AD vs CT con el mismo n  (análisis principal)",
      "¿Cuánto cambia la red de co-expresión entre AD y CT en cada región?")

# People
label(4, y0 + 66, "CT: se usan todas las personas", face = "bold", colour = COL_CT)
label(4, y0 + 62.5, "ej. DLPFC: las 141", colour = INK_SECONDARY)
crowd("ct1", 6, y0 + 46, 8, 2, COL_CT)

label(4, y0 + 37.5, "AD: se sortean tantas personas como en CT", face = "bold", colour = COL_AD)
label(4, y0 + 34, "ej. DLPFC: 141 de 289, con la misma proporción de mujeres que CT", colour = INK_SECONDARY)
drawn <- c(1, 3, 4, 6, 9, 10, 13, 15, 18, 19, 21, 24)
crowd("ad1", 6, y0 + 9, 8, 3, if_else(seq_len(24) %in% drawn, COL_AD, FADED))
label(4, y0 + 3.5, "En gris: personas que no salieron en ese sorteo", size = 5.5, colour = INK_SECONDARY)

# ARACNe-AP
line(42, y0 + 51, 58, y0 + 51)
label(50, y0 + 53.5, "ARACNe-AP", size = 5.5, hjust = 0.5, colour = INK_SECONDARY)
network(67, y0 + 51, 6, EDGES_CT, COL_CT)
label(67, y0 + 42.5, "1 red CT", hjust = 0.5, face = "bold", colour = COL_CT)

line(42, y0 + 17, 58, y0 + 17)
label(50, y0 + 19.5, "ARACNe-AP", size = 5.5, hjust = 0.5, colour = INK_SECONDARY)
label(50, y0 + 14, "× 10 sorteos", size = 6, hjust = 0.5, face = "bold", colour = COL_AD)
walk(2:0, \(k) box(59.5 + 1.3 * k, 74.5 + 1.3 * k, y0 + 9.5 + 1.3 * k, y0 + 24.5 + 1.3 * k,
                   fill = "white", colour = COL_AD))
network(67, y0 + 17, 5.5, EDGES_AD, COL_AD)
label(67, y0 + 5.5, "10 redes AD", hjust = 0.5, face = "bold", colour = COL_AD)

# Comparison
line(76, y0 + 49, 92, y0 + 40)
line(77, y0 + 24, 94, y0 + 31)
label(104, y0 + 48, "Se compara cada red AD con la red CT", face = "bold", hjust = 0.5)
venn("v1", 104, y0 + 36, 7, c(COL_CT, COL_AD))
label(97.5, y0 + 36, "CT", hjust = 0.5, face = "bold", colour = COL_CT)
label(110.5, y0 + 36, "AD", hjust = 0.5, face = "bold", colour = COL_AD)
label(104, y0 + 25.5, "J = enlaces compartidos / enlaces en total", size = 6, hjust = 0.5)
label(104, y0 + 22, "J = 1: redes idénticas · J = 0: nada en común", size = 5.5, hjust = 0.5, colour = INK_SECONDARY)

box(84, 128, y0 + 2, y0 + 17, fill = "grey96", colour = "grey80")
label(86, y0 + 14.5, "¿Por qué el mismo n?", size = 6, face = "bold")
label(86, y0 + 11.5, "Con más personas, ARACNe detecta más enlaces.", size = 5.5)
label(86, y0 + 8.5, "Si AD tuviera 289 personas y CT 141, las redes", size = 5.5)
label(86, y0 + 5.5, "serían distintas solo por eso.", size = 5.5)

# Result: 10 J values per region (analysis 1)
line(119, y0 + 36, 126, y0 + 36)
label(128, y0 + 62, "Resultado: 10 valores de J por región", face = "bold")
j_to_y <- \(j) y0 + 18 + j / 0.08 * 38
line(137, j_to_y(0), 137, j_to_y(0.08), colour = INK, head = FALSE, linewidth = PUB_LINE_WIDTH)
walk(c(0, 0.02, 0.04, 0.06, 0.08), \(j) {
  line(136.2, j_to_y(j), 137, j_to_y(j), colour = INK, head = FALSE, linewidth = PUB_LINE_WIDTH)
  label(135.6, j_to_y(j), sprintf("%.2f", j), size = 5, hjust = 1, colour = INK_SECONDARY)
})
label(129.5, j_to_y(0.04), "J (AD vs CT)", size = 5.5, hjust = 0.5, angle = 90)
regions_a <- c("DLPFC", "HCN", "PCC", "TCX", "CBE")
jitter_x <- c(-1.2, -0.6, 0, 0.6, 1.2, -0.9, -0.3, 0.3, 0.9, 0)
walk(regions_a, \(r) {
  x <- 143 + 8 * (match(r, regions_a) - 1)
  j <- index |> filter(design == "matched", region == r) |> arrange(replicate) |> pull(jaccard)
  dot(x + jitter_x[seq_along(j)], j_to_y(j), colour = COL_REGION[[r]], size = 1)
  label(x, j_to_y(0) - 3, r, size = 5.5, hjust = 0.5)
})
label(158, y0 + 9.5, "J reales. DLPFC tiene más personas (141):\nsu J más alta no es menos rewiring → índice (2)",
      size = 5.2, hjust = 0.5, colour = INK_SECONDARY)


# ---- Panel b: equal_n (section 3) -------------------------------------------------------

y0 <- PANEL_Y[["b"]]
title(y0, "3", "Mismo n en todas las regiones  (robustez)",
      "En el análisis 1 cada región tiene un n distinto y J_ref se extrapola. ¿Se mantiene el orden de las regiones con el mismo n?")

n_to_w <- \(n) n * 0.2 # bar length (mm) per person
bars <- function(top, title_text, n) {
  label(4, top, title_text, face = "bold")
  iwalk(n, \(value, region) {
    y <- top - 6 - 5 * (match(region, names(n)) - 1)
    label(14, y, region, size = 6, hjust = 1)
    box(16, 16 + n_to_w(value), y - 1.7, y + 1.7, fill = COL_REGION[[region]], colour = NA)
    label(17 + n_to_w(value), y, value, size = 5.5, colour = INK_SECONDARY)
  })
}
bars(y0 + 63, "Análisis 1: n distinto por región", c(DLPFC = 141, HCN = 94, PCC = 99))
line(16 + n_to_w(90), y0 + 44.5, 16 + n_to_w(90), y0 + 60, colour = INK_SECONDARY, head = FALSE, linetype = "dashed", linewidth = 0.3)
label(16 + n_to_w(90), y0 + 42.5, "n = 90", size = 5.5, hjust = 0.5, colour = INK_SECONDARY)
bars(y0 + 34, "Análisis 3: n = 90 en todas", c(DLPFC = 90, HCN = 90, PCC = 90))
label(4, y0 + 9, "90 es apenas menos que el grupo\nmás chico (HCN CT: 94 personas)", size = 5.5, colour = INK_SECONDARY, vjust = 0.5)

line(56, y0 + 40, 64, y0 + 40)

# In each region and each draw: 90 CT and 90 AD
label(68, y0 + 63, "En cada región y en cada sorteo:", face = "bold")
label(68, y0 + 57.5, "se sortean 90 CT", colour = COL_CT, face = "bold")
crowd("ct2", 71, y0 + 47, 5, 1, COL_CT)
label(68, y0 + 35.5, "se sortean 90 AD", colour = COL_AD, face = "bold")
crowd("ad2", 71, y0 + 25, 5, 1, COL_AD)
line(90, y0 + 49.5, 94, y0 + 49.5)
line(90, y0 + 27.5, 94, y0 + 27.5)
network(99, y0 + 50, 4.5, EDGES_CT, COL_CT)
network(99, y0 + 28, 4.5, EDGES_AD, COL_AD)
line(104, y0 + 48, 109, y0 + 42)
line(104, y0 + 30, 109, y0 + 36)
label(110, y0 + 39, "J(AD, CT)", face = "bold")
label(68, y0 + 14, "× 10 sorteos, en cada una de las 3 regiones de ROSMAP\n(DLPFC, HCN y PCC): 60 redes", size = 5.5, colour = INK_SECONDARY)

line(123, y0 + 39, 129, y0 + 39)

# Ranking: same order in both analyses? (mean index, most rewired first)
label(131, y0 + 63, "¿Se mantiene el orden?", face = "bold")
label(140, y0 + 57, "Análisis 1", size = 6, hjust = 0.5, face = "bold")
label(171, y0 + 57, "Análisis 3", size = 6, hjust = 0.5, face = "bold")
order_1 <- matched_rosmap$region
order_2 <- index |>
  filter(design == "equal_n") |>
  group_by(region) |>
  summarise(index = mean(index)) |>
  arrange(index) |>
  pull(region)
n_same <- sum(region_order$same_order)
mean_tau <- mean(region_order$kendall_tau)
rank_y <- \(r) y0 + 51 - 8 * (r - 1)
walk(1:3, \(r) {
  label(131, rank_y(r), paste0(r, "."), size = 6)
  box(134, 146, rank_y(r) - 2.5, rank_y(r) + 2.5, fill = COL_REGION[[order_1[r]]], colour = NA)
  label(140, rank_y(r), order_1[r], size = 6, hjust = 0.5, face = "bold", colour = "white")
  box(165, 177, rank_y(r) - 2.5, rank_y(r) + 2.5, fill = COL_REGION[[order_2[r]]], colour = NA)
  label(171, rank_y(r), order_2[r], size = 6, hjust = 0.5, face = "bold", colour = "white")
  line(146.5, rank_y(r), 164.5, rank_y(match(order_1[r], order_2)), colour = COL_REGION[[order_1[r]]], head = FALSE)
})
label(155.5, y0 + 30, if (identical(order_1, order_2)) "mismo orden" else "otro orden",
      size = 6, hjust = 0.5, face = "bold", colour = NPG[["green"]])
label(131, y0 + 22, "1 = la región con más rewiring (índice promedio)", size = 5.5, colour = INK_SECONDARY)
label(131, y0 + 14, sprintf(
  "Resultado: el mismo orden en %d de %d sorteos\n(τ de Kendall promedio = %.2f)", n_same, nrow(region_order), mean_tau
), size = 6)


# ---- Panel c: reference J (section 2) -------------------------------------------------------
# Top row: how J(A, B) is measured and in which groups.
# Bottom row: the reference model (one line per group, common slope) with the
# real halves, and the rewiring index of analysis 1.

y0 <- PANEL_Y[["c"]]
title(y0, "2", "J de referencia  (¿cuánto se parecen dos redes sin ninguna diferencia biológica?)",
      "Dos redes del mismo grupo nunca salen idénticas, porque se hacen con personas distintas. ¿Cuánto se parecen solo por eso?",
      top = y0 + PANEL_H[["c"]])

# One group split into two halves with nobody in common (top row)
yt <- y0 + 56
label(4, yt + 65, "Un solo grupo", face = "bold", colour = COL_AD)
label(4, yt + 61.5, "ej. DLPFC AD (289 personas)", size = 6, colour = INK_SECONDARY)
crowd("grp", 6, yt + 27, 4, 4, rep(c(COL_HALF[["B"]], COL_HALF[["A"]]), each = 8))
line(23, yt + 45, 33, yt + 52)
line(23, yt + 31, 33, yt + 24)

label(43, yt + 64.5, "Mitad A (n = 100)", size = 6, hjust = 0.5, face = "bold", colour = COL_HALF[["A"]])
crowd("hA", 37, yt + 48, 4, 2, COL_HALF[["A"]])
label(43, yt + 37, "nadie está\nen las dos", size = 5.5, hjust = 0.5, colour = INK_SECONDARY)
crowd("hB", 37, yt + 15, 4, 2, COL_HALF[["B"]])
label(43, yt + 10.5, "Mitad B (n = 100)", size = 6, hjust = 0.5, face = "bold", colour = COL_HALF[["B"]])

line(53, yt + 53, 59, yt + 53)
line(53, yt + 20, 59, yt + 20)
network(65, yt + 53, 5, EDGES_A, COL_HALF[["A"]])
network(65, yt + 20, 5, EDGES_B, COL_HALF[["B"]])
label(65, yt + 45, "red A", size = 6, hjust = 0.5, face = "bold", colour = COL_HALF[["A"]])
label(65, yt + 12, "red B", size = 6, hjust = 0.5, face = "bold", colour = COL_HALF[["B"]])

line(71, yt + 50, 80, yt + 41)
line(71, yt + 23, 80, yt + 31)
venn("v3", 87, yt + 36, 6, COL_HALF)
label(87, yt + 26, "J(A, B)", hjust = 0.5, face = "bold")
label(87, yt + 22.5, "× 5 sorteos", size = 5.5, hjust = 0.5, colour = INK_SECONDARY)
line(95, yt + 45, 100, yt + 50)  # to the table of groups
line(87, yt + 19.5, 87, y0 + 58) # down to the chart

# Groups measured (top row, right)
tx <- 102
label(tx, yt + 65, "Grupos medidos", face = "bold")
label(tx + 3, yt + 59.5, "Grupo", size = 5.5, face = "bold", colour = INK_SECONDARY)
label(tx + 25, yt + 59.5, "n de cada mitad", size = 5.5, face = "bold", colour = INK_SECONDARY)
label(tx + 45, yt + 59.5, "Para qué sirve", size = 5.5, face = "bold", colour = INK_SECONDARY)
groups_c <- tribble(
  ~group, ~region, ~shape, ~n_text, ~use,
  "DLPFC AD", "DLPFC", 16, "60, 100 y 140", "da la pendiente b y la J_ref de DLPFC",
  "HCN AD", "HCN", 16, "85 (el máximo)", "su nivel → J_ref de HCN",
  "PCC AD", "PCC", 16, "75 (el máximo)", "su nivel → J_ref de PCC",
  "DLPFC CT", "DLPFC", 17, "70", "solo para el modelo",
  "TCX, CBE", NA, NA, "—", "sin curva (Mayo) → J directa"
)
pwalk(mutate(groups_c, k = row_number()), \(group, region, shape, n_text, use, k) {
  y <- yt + 54.5 - 5 * (k - 1)
  colour <- if (is.na(region)) "grey60" else COL_REGION[[region]]
  if (!is.na(shape)) dot(tx + 1, y, colour = colour, size = 1.8, shape = shape)
  label(tx + 3, y, group, size = 6, face = "bold", colour = colour)
  label(tx + 25, y, n_text, size = 5.5)
  label(tx + 45, y, use, size = 5.5)
})
label(tx, yt + 27, paste0(
  "• Una mitad de n personas pide 2n en el grupo: HCN AD (171) y PCC AD (150)\n",
  "  no llegan al n de su comparación (94 y 99), así que su recta se extrapola."
), size = 5.5, vjust = 1, colour = INK_SECONDARY)
label(tx, yt + 18.5, paste0(
  "• Por qué una recta: en DLPFC AD, J sube lo mismo por cada persona\n",
  "  (falta de ajuste: recta p = 0.66; log(n) p = 0.0001)."
), size = 5.5, vjust = 1, colour = INK_SECONDARY)

# Reference model with the real halves (bottom row, left)
label(4, y0 + 62, "J de referencia: una recta por grupo", face = "bold")
n_to_x <- \(n) 18 + (n - 55) * 0.95
jref_to_y <- \(j) y0 + 12 + (j - 0.025) / 0.065 * 42
axis_line <- \(...) line(..., colour = INK, head = FALSE, linewidth = PUB_LINE_WIDTH)
axis_line(n_to_x(55), jref_to_y(0.025), n_to_x(150), jref_to_y(0.025))
axis_line(n_to_x(55), jref_to_y(0.025), n_to_x(55), jref_to_y(0.09))
walk(c(60, 80, 100, 120, 140), \(n) {
  axis_line(n_to_x(n), jref_to_y(0.025), n_to_x(n), jref_to_y(0.025) - 0.8)
  label(n_to_x(n), jref_to_y(0.025) - 2.8, n, size = 5, hjust = 0.5, colour = INK_SECONDARY)
})
walk(c(0.03, 0.05, 0.07, 0.09), \(j) {
  axis_line(n_to_x(55) - 0.8, jref_to_y(j), n_to_x(55), jref_to_y(j))
  label(n_to_x(55) - 1.4, jref_to_y(j), sprintf("%.2f", j), size = 5, hjust = 1, colour = INK_SECONDARY)
})
label(n_to_x(100), y0 + 4, "n (personas en cada red)", size = 5.5, hjust = 0.5)
label(7, jref_to_y(0.0575), "J (índice de Jaccard)", size = 5.5, hjust = 0.5, angle = 90)

group_region <- c(DLPFC_AD = "DLPFC", DLPFC_CT = "DLPFC", ACC_AD = "HCN", PCC_AD = "PCC")
b <- ref_model$slope[[1]]

# Lines: solid over the measured n, dotted up to the n of the comparison
# DLPFC first, so the short dotted lines of HCN and PCC are drawn on top of it
pwalk(filter(ref_model, reference_of != "") |> arrange(group != "DLPFC_AD"), \(group, intercept, n_min, n_max, reference_of, ...) {
  colour <- COL_REGION[[group_region[[group]]]]
  n_target <- matched_rosmap$n[matched_rosmap$reference_group == group]
  at <- \(n) jref_to_y(intercept + b * n)
  if (n_max > n_min) line(n_to_x(n_min), at(n_min), n_to_x(n_max), at(n_max), colour = colour, head = FALSE, linewidth = 0.5)
  if (n_target > n_max) {
    line(n_to_x(n_max), at(n_max), n_to_x(n_target), at(n_target),
         colour = colour, head = FALSE, linetype = "22", linewidth = 0.5)
  }
})

# Halves: 5 replicates (small) and their mean (large)
curve_pts <- ref_curve |>
  mutate(region = group_region[group], shape = if_else(grepl("_CT$", group), 17, 16)) |>
  group_by(table) |>
  mutate(k = row_number()) |>
  ungroup()
dot(n_to_x(curve_pts$n) + (curve_pts$k - 3) * 0.45, jref_to_y(curve_pts$jaccard),
    colour = COL_REGION[curve_pts$region], size = 0.6, shape = curve_pts$shape)
curve_means <- curve_pts |>
  group_by(table, region, shape, n) |>
  summarise(j = mean(jaccard), .groups = "drop")
dot(n_to_x(curve_means$n), jref_to_y(curve_means$j), colour = COL_REGION[curve_means$region],
    size = 1.9, shape = curve_means$shape)

# J_ref at the n of each comparison (open) and the observed J(AD, CT) (cross)
pwalk(matched_rosmap, \(region, n, j, j_ref, ...) {
  x <- n_to_x(n)
  line(x, jref_to_y(j_ref) - 1.1, x, jref_to_y(j) + 1, colour = COL_AD, linewidth = 0.35)
  dot(x, jref_to_y(j_ref), colour = COL_REGION[[region]], size = 2.1, shape = 21, fill = "white")
  dot(x, jref_to_y(j), colour = INK, size = 1.6, shape = 4)
})
label_target <- \(region, dx, dy, hjust) {
  r <- filter(matched_rosmap, region == !!region)
  label(n_to_x(r$n) + dx, jref_to_y(r$j) + dy, region, size = 5.5, face = "bold",
        hjust = hjust, colour = COL_REGION[[region]])
}
label_target("HCN", 0, -2.8, 0.5)
label_target("PCC", 1.8, 0, 0)
label_target("DLPFC", 1.8, 0, 0)

label(21, y0 + 54, paste0(
  sprintf("Pendiente común b = %.4f por persona,\n", b),
  "de DLPFC AD (el único grupo con varios n).\n",
  "Cada grupo tiene su nivel: la recta pasa por su punto"
), size = 5.3, vjust = 1)
a_dlpfc <- ref_model$intercept[ref_model$group == "DLPFC_AD"]
line(52, y0 + 44, n_to_x(114), jref_to_y(a_dlpfc + b * 114) + 1.4)

# Legend (empty corner of the chart)
lx <- 72
dot(lx + 0.5, y0 + 28, colour = COL_REGION[["DLPFC"]], size = 0.6)
dot(lx + 2.3, y0 + 28, colour = COL_REGION[["DLPFC"]], size = 1.9)
label(lx + 5, y0 + 28, "dos mitades: 5 sorteos y su promedio", size = 5.2)
line(lx, y0 + 24.5, lx + 2, y0 + 24.5, colour = INK_SECONDARY, head = FALSE, linewidth = 0.5)
line(lx + 2.4, y0 + 24.5, lx + 4.4, y0 + 24.5, colour = INK_SECONDARY, head = FALSE, linetype = "22", linewidth = 0.5)
label(lx + 5, y0 + 24.5, "recta medida · extrapolada", size = 5.2)
dot(lx + 1.5, y0 + 21, colour = INK_SECONDARY, size = 2.1, shape = 21, fill = "white")
label(lx + 5, y0 + 21, "J_ref: la recta en el n de la comparación", size = 5.2)
dot(lx + 1.5, y0 + 17.5, colour = INK, size = 1.6, shape = 4)
label(lx + 5, y0 + 17.5, "J(AD, CT) observada (promedio de 10)", size = 5.2)

# Rewiring index (bottom row, right)
bx <- 116
box(bx, 181, y0 + 2, y0 + 64, fill = "grey96", colour = "grey80")
label(bx + 2, y0 + 60, "Índice de rewiring", size = 6.5, face = "bold")
label(bx + 2, y0 + 55.5, "J(AD, CT) / J_ref(n)", size = 6.5)
label(bx + 2, y0 + 50, "≈ 1: sin rewiring", size = 6, face = "bold")
label(bx + 2, y0 + 47, "AD y CT se parecen tanto como dos\nmitades del mismo grupo",
      size = 5.5, vjust = 1, colour = INK_SECONDARY)
label(bx + 2, y0 + 39.5, "< 1: hay rewiring", size = 6, face = "bold", colour = COL_AD)
label(bx + 2, y0 + 36.5, "AD y CT difieren más de lo que explica\ntener personas distintas",
      size = 5.5, vjust = 1, colour = INK_SECONDARY)

cols <- c(region = bx + 2, n = bx + 19, j = bx + 30, j_ref = bx + 42, index = bx + 55)
label(cols[["region"]], y0 + 26.5, "Región", size = 5.3, face = "bold", colour = INK_SECONDARY)
label(cols[["n"]], y0 + 26.5, "n", size = 5.3, face = "bold", hjust = 0.5, colour = INK_SECONDARY)
label(cols[["j"]], y0 + 26.5, "J(AD, CT)", size = 5.3, face = "bold", hjust = 0.5, colour = INK_SECONDARY)
label(cols[["j_ref"]], y0 + 26.5, "J_ref", size = 5.3, face = "bold", hjust = 0.5, colour = INK_SECONDARY)
label(cols[["index"]], y0 + 26.5, "índice", size = 5.3, face = "bold", hjust = 0.5, colour = INK_SECONDARY)
pwalk(mutate(matched_rosmap, k = row_number()), \(region, n, j, j_ref, index, k, ...) {
  y <- y0 + 23 - 3.3 * (k - 1)
  label(cols[["region"]], y, region, size = 5.5, face = "bold", colour = COL_REGION[[region]])
  label(cols[["n"]], y, n, size = 5.5, hjust = 0.5)
  label(cols[["j"]], y, sprintf("%.3f", j), size = 5.5, hjust = 0.5)
  label(cols[["j_ref"]], y, sprintf("%.3f", j_ref), size = 5.5, hjust = 0.5)
  label(cols[["index"]], y, sprintf("%.2f", index), size = 5.5, face = "bold", hjust = 0.5)
})
sens <- matched_rosmap |>
  filter(index_low != index_high) |>
  mutate(text = sprintf("%s %.2f–%.2f", region, pmin(index_low, index_high), pmax(index_low, index_high)))
label(bx + 2, y0 + 11.5, "Mayo (TCX, CBE): sin índice, se compara la J directa", size = 5.2, colour = INK_SECONDARY)
label(bx + 2, y0 + 8, paste0(
  "Supuesto: HCN y PCC con la pendiente de DLPFC AD.\n",
  "Con b ±20 %: ", paste(sens$text, collapse = " · ")
), size = 5.2, vjust = 1, colour = INK_SECONDARY)


# ---- Panel separators -------------------------------------------------------

walk(PANEL_Y[c("a", "c")] - 1, \(y) line(2, y, 181, y, colour = "grey80", head = FALSE, linewidth = 0.3))


# ---- Plot ----------------------------------------------------------------------

L <- map(layers, list_rbind)

p <- ggplot() +
  geom_rect(
    data = L$rect,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, colour = colour, linetype = linetype),
    linewidth = 0.3
  ) +
  geom_polygon(data = L$poly, aes(x = x, y = y, group = group, fill = fill, alpha = alpha), colour = NA) +
  geom_segment(
    data = filter(L$seg, !head),
    aes(x = x, y = y, xend = xend, yend = yend, colour = colour, linetype = linetype, linewidth = linewidth)
  ) +
  geom_segment(
    data = filter(L$seg, head),
    aes(x = x, y = y, xend = xend, yend = yend, colour = colour, linetype = linetype, linewidth = linewidth),
    arrow = arrow(length = unit(1.2, "mm"), type = "closed")
  ) +
  geom_point(data = L$point, aes(x = x, y = y, colour = colour, size = size, shape = shape, fill = fill), stroke = 0.4) +
  geom_text(
    data = L$text,
    aes(x = x, y = y, label = text, size = size, fontface = face, colour = colour, hjust = hjust, vjust = vjust, angle = angle),
    family = PUB_FONT, lineheight = 0.95
  ) +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_alpha_identity() +
  scale_size_identity() +
  scale_shape_identity() +
  scale_linetype_identity() +
  scale_linewidth_identity() +
  scale_x_continuous(limits = c(0, WIDTH), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, HEIGHT), expand = c(0, 0)) +
  coord_fixed() +
  theme_pub() +
  theme(
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    plot.margin = margin(0, 0, 0, 0)
  )

save_pub(p, out_file, width = WIDTH, height = HEIGHT)
message("Saved ", out_file, ".pdf and .jpeg")
