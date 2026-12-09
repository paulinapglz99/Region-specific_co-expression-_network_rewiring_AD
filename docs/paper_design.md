# Diseño del paper

Estado al 2026-12-08. Dos figuras principales, cuatro figuras suplementarias y cinco tablas suplementarias. Los métodos en inglés están en `docs/methods.md`. Los números de los pies de figura salen de las corridas del 2026-12-02 (Figura 1, S1, S2), 2026-12-07 (Figura 2) y 2026-12-08 (S3, S4).

## Mensaje

**En una frase:** el rewiring de las redes de co-expresión en AD es específico de región. No desarma los módulos de genes: cambia los vecinos de genes dentro de módulos que siguen existiendo, y afecta sobre todo a genes cuyo nivel de expresión no cambia.

**Enfoque:** biología primero. El método (n igualado y una J de referencia) se presenta como lo que hace posible la comparación entre regiones, no como el resultado principal.

**Predicción registrada antes de inferir las redes:** TCX, afectada temprano en AD, tiene más rewiring que CBE, relativamente preservado. No se cumplió (J de TCX 0.0433 > CBE 0.0410, p = 2.5 × 10⁻⁴) y se reporta así.

## Diseño

**Datos.** AMP-AD RNA-seq Harmonization Study, cuentas residualizadas por sageseqr.
- ROSMAP: DLPFC, PCC y HCN.
- Mayo: TCX y CBE.
- AD y CT según la metadata armonizada. Grupos AD/CT: DLPFC 289/141, HCN 171/94, PCC 150/99, TCX 80/68, CBE 79/65.

> **HCN es la cabeza del núcleo caudado.** En AMP-AD se llama `ACC` (muestras `-AC`), pero no es corteza cingulada anterior. El pipeline conserva el código `ACC` y las figuras muestran HCN.

**Redes.** ARACNe-AP con todos los genes como reguladores (MI a p = 10⁻⁸, 100 bootstraps). Enlaces sin dirección ni peso. Cada red usa un submuestreo de donantes con la proporción de sexos del grupo CT:
1. **n igualado (diseño principal):** una red con todos los CT de la región contra 10 redes de submuestras AD del mismo n (141, 94, 99, 68 y 65).
2. **n común:** en ROSMAP, AD y CT a n = 90, 10 veces (robustez, Figura S2c).
3. **Mitades disjuntas:** dos submuestras sin donantes en común del mismo grupo, 5 veces (DLPFC AD a n = 60, 100 y 140; DLPFC CT 70; HCN AD 85; PCC AD 75). Dan la J de referencia, el ruido de cada gen y la referencia de cohesión de los módulos.

**Medidas.**
- **Índice de rewiring** (solo ROSMAP): J(AD, CT) / J_ref(n). J_ref sale de una recta por grupo con pendiente común (J = a_grupo + b · n), ajustada con las mitades disjuntas. 1 = sin rewiring.
- **Mayo** se compara con la J directa: sus grupos son muy chicos para tener mitades.
- **Rewiring de un gen:** 1 − Jaccard de sus vecinos en AD y en CT, promediado en las 10 redes AD. Se ajusta por grado, expresión media y, en ROSMAP, ruido del gen (lo que cambian sus vecinos entre dos mitades AD). Recableados = top 10%; robustos = top 10% en ≥ 8 de las 10 réplicas.
- **Módulos de CT:** comunidades de Leiden de la red CT con ≥ 50 genes, con nombre por su término GO BP más significativo.
- **Cruce de conjuntos de genes** (recableados × DE, × módulos, × TF): odds ratio con 1,000 permutaciones dentro de deciles de expresión × grado.

## Historia

| # | Pregunta | Respuesta | Figura |
|---|---|---|---|
| 1 | ¿Se pueden comparar redes de regiones con distinto n? | No directamente: J sube con n sin diferencia biológica. Se corrige con J_ref(n) | 1a, S2a |
| 2 | ¿Cuánto rewiring hay en cada región? | HCN es la más recableada de ROSMAP (índice 0.84), luego PCC (0.87) y DLPFC (0.89). En Mayo, TCX no está más recableado que CBE | 1b, 1c |
| 3 | ¿Cambia la estructura de la red, más allá de enlaces sueltos? | Sí: el grado y las comunidades cambian, y no por diferencias de densidad | 1d–1f |
| 4 | ¿Las regiones recablean los mismos genes? | Las de ROSMAP comparten genes recableados más de lo esperado | 1g |
| 5 | ¿Hay genes recableados en varias regiones? | Un núcleo de 27 genes, casi todos en DLPFC, HCN y PCC | 2a |
| 6 | ¿AD desarma módulos enteros? | No más que el azar. Los genes recableados se concentran en sinapsis, mielina y metabolismo | 2b |
| 7 | ¿Los recableados son los genes DE? | Más del 90% no son DE, aunque en ROSMAP se solapan con el DE más de lo esperado | 2c |
| 8 | ¿Qué significa recablearse para un gen? | SLC5A3 pierde casi todos sus vecinos de CT y gana otros, de otro módulo | 2d, 2e, S3 |
| 9 | ¿Los factores de transcripción dirigen el rewiring? | No: no están enriquecidos entre los recableados y ninguno cambia de actividad | S4 |

## Figuras principales

Cada figura tiene su carpeta en `results/figures/` con la figura completa y un archivo por panel, en PDF y JPEG. Los paneles no llevan título: lo que muestran va en el pie de figura.

### Figura 1. El rewiring de las redes de co-expresión en AD es específico de región

Regla `plot_network_metrics`. El panel a está hecho a mano (`docs/figures/figure1a.pdf`) y la regla lo inserta.

**Acomodo:** arriba, a | b sobre c; abajo, d | e sobre f | g.
- **a.** Regiones del estudio y diseño de las redes.
- **b.** Índice de rewiring en ROSMAP, un punto por réplica AD.
- **c.** J directa en Mayo, con la p de la predicción TCX vs CBE.
- **d.** Similitud de estructura AD vs CT: correlación del grado contra NMI de las comunidades.
- **e, f.** Grado medio de la red CT y de las redes AD, ROSMAP (e) y Mayo (f).
- **g.** Genes recableados robustos compartidos entre pares de regiones.

> **Figure 1. Alzheimer's disease rewires gene co-expression networks in a region-specific manner.**
> **a**, Brain regions studied in two cohorts: ROSMAP (dorsolateral prefrontal cortex, DLPFC; posterior cingulate cortex, PCC; head of the caudate nucleus, HCN) and Mayo (temporal cortex, TCX; cerebellum, CBE). Left, medial view; right, lateral view. Colours identify regions in all panels. In each region, one co-expression network was inferred from all control (CT) donors and ten from random subsamples of AD donors of the same size and sex ratio (n = 141, 94, 99, 68 and 65 for DLPFC, HCN, PCC, TCX and CBE). **b**, Rewiring index, J(AD, CT) / J_ref(n), in ROSMAP, where J is the edge Jaccard index and J_ref(n) the J expected between two networks of the same group with n donors (Supplementary Fig. S2a). Dashed line, no rewiring; values further left indicate more rewiring. **c**, Edge Jaccard index J(AD, CT) in Mayo, where no reference could be estimated; lower values indicate more rewiring. P, two-sided Wilcoxon rank-sum test. TCX networks have three more donors than CBE networks, which alone raises J by ~0.0018. In **b** and **c**: small dots, AD subsamples; large dot and black bar, mean ± s.d.; regions ordered by mean. **d**, Similarity of network structure between each AD network and the CT network of its region, over genes with edges in both: Spearman correlation of gene degree (x) and normalized mutual information (NMI) of Leiden communities (y). Small dots, AD subsamples; large dot, mean; ellipse, 68% normal ellipse. Lower values indicate larger changes in hubs and modules. **e**, **f**, Mean degree of the CT network (blue) and of the AD networks (red; small dots, subsamples; large dot, mean) in ROSMAP (**e**) and Mayo (**f**); arrows go from CT to the AD mean. Long arrows indicate density differences between AD and CT, under which J must be read with care. **g**, Overlap of robust rewired genes (top 10% by adjusted rewiring in at least 8 of 10 AD subsamples) between regions. Diagonal, robust rewired genes per region; lower triangle, shared genes, coloured by the odds ratio of Fisher's exact test over genes analysed in both regions (odds ratios below 1 in white); asterisk, q < 0.05 (Benjamini–Hochberg across the 10 pairs). Rewiring was adjusted for gene-level noise in ROSMAP but not in Mayo.

### Figura 2. Qué se recablea

Regla `plot_figure2`. Sale de `results/genes/` (rewiring por gen y pruebas) y `results/modules/` (módulos de CT, GO, cohesión y vecinos de SLC5A3).

**Acomodo:** arriba, a | b sobre c; abajo, d | e. ROSMAP y Mayo se separan con un espacio entre columnas, sin nombre de cohorte.
- **a.** Núcleo compartido: genes recableados robustos en ≥ 3 regiones (27), con un punto si son DE.
- **b.** Módulos de CT: color = cohesión en AD contra el azar; punto = odds ratio de genes recableados en el módulo. Los nombres de más de 48 caracteres se cortan con «…» (completos en la tabla S3).
- **c.** % de genes DE entre los recableados contra el esperado. Mayo desvanecido: su rewiring no tiene corrección por ruido.
- **d.** Ego network de SLC5A3 en HCN.
- **e.** Cuántos vecinos pierde, conserva y gana SLC5A3 en cada región, sin nombre de cohorte (ROSMAP arriba, Mayo abajo, separados por un espacio).

**Por qué SLC5A3 en HCN:** SLC5A3 es recableado robusto en 4 regiones; HCN es la región más recableada y ahí pierde y gana en proporciones parecidas (29 y 21).

**Resultados clave:**
- **b.** Ningún módulo pierde ni gana cohesión más que por azar (q ≥ 0.74). Los recableados se concentran en sinapsis (HCN, OR 2.1), mielina (PCC 2.4, HCN 1.6), catabolismo (DLPFC 1.7) y fosforilación oxidativa (PCC 1.4), y faltan en traducción (HCN 0.42, DLPFC 0.36).
- **c.** DE entre recableados contra esperado: DLPFC 5.9% vs 2.8%, HCN 6.6% vs 3.8%, PCC 7.3% vs 4.8%, todos q < 0.01.
- **d, e.** En HCN, SLC5A3 pierde 29 de sus 37 vecinos de CT, casi todos de su propio módulo («chromosome organization»), conserva 6 y gana 21, 10 de ellos del módulo «tRNA metabolic process». Los módulos como conjunto se mantienen, pero un gen puede cambiar de módulo.

> **Figure 2. AD rewiring changes the neighbours of genes within gene modules that hold together.**
> **a**, Genes robustly rewired (top 10% by adjusted rewiring in at least 8 of 10 AD subsamples) in at least three regions. Coloured tile, robustly rewired in that region; black dot, also differentially expressed (DE; adjusted P < 0.05 and |fold change| > 1.2). Rewiring of a gene, 1 − Jaccard index between its neighbours in AD and in CT, averaged over the 10 AD networks and adjusted for degree, mean expression and, in ROSMAP, gene-level noise. **b**, Gene modules of the CT network of each region (Leiden communities with at least 50 genes), labelled with their most significant Gene Ontology Biological Process term (dagger, q ≥ 0.05; long terms shortened, full names in Supplementary Table S3). Colour, cohesion of the module in AD relative to chance: cohesion is the fraction of the edges touching module genes that stay within the module; the transfer of cohesion from the CT network to each AD network was compared with the transfer between two disjoint halves of the AD group (5 pairs; 105–112 reference modules per region), adjusted for module size (log-linear fit); 1, as expected by chance; grey, no reference (Mayo). No module differed from chance (Benjamini–Hochberg q ≥ 0.74). Dots, odds ratio of rewired genes (top 10%) in the module; filled, q < 0.05 (1,000 permutations of the rewired labels within deciles of mean expression and degree; Benjamini–Hochberg across modules). ROSMAP and Mayo columns are separated by a gap. **c**, Percentage of DE genes among rewired genes (top 10%; coloured) and the percentage expected for genes of the same expression and degree (open); asterisk, q < 0.05 (permutation test as in **b**). Faded, Mayo regions, whose rewiring is not corrected for gene-level noise. **d**, Neighbours of *SLC5A3* in HCN, the region with the most rewiring, coloured by the CT module of each neighbour. Lost (left, blue): neighbour in the CT network present in at most 2 of the 10 AD networks. Gained (right, red): absent from the CT network and present in at least 8 of 10. Kept (top, grey): in the CT network and in at least 8 of 10. **e**, Number of neighbours of *SLC5A3* lost, kept and gained in AD in each region, with the same definitions and colours as in **d**; ROSMAP regions above, Mayo below. Ego networks of the other regions in Supplementary Fig. S3.

## Figuras suplementarias

### Figura S1. Demografía de los grupos

Regla `plot_demographics`. Una columna de facetas por región, agrupadas por estudio; en cada una, CT y AD. Muestra que AD y CT difieren en sexo y edad (por eso se iguala la proporción de sexos), que Mayo tiene grupos más chicos y que las regiones de un estudio comparten donantes.

> **Figure S1. Demographics of the AD and control groups.**
> For each region and diagnosis: **a**, number of donors; **b**, sex; **c**, age at death (ages of 90 or more are censored as 90+); **d**, number of APOE ε4 alleles; **e**, RNA integrity number (RIN); **f**, post-mortem interval (PMI). Dots, samples; boxes, median and interquartile range. **g**, Number of donors with samples in each combination of regions, per cohort. Data from the AMP-AD RNA-seq Harmonization Study (ROSMAP and Mayo); AD and CT as defined in the harmonized metadata. Summary values and tests in Supplementary Table S1.

### Figura S2. Calibración y robustez de los resultados principales

Regla `plot_figureS2`. Junta paneles de `plot_network_metrics` (a–c) y `plot_figure2` (d, e).
- **a.** Curva J_ref(n): de dónde sale el denominador del índice de la Figura 1b.
- **b.** J directa AD vs CT en las 5 regiones, antes de normalizar.
- **c.** Índice con n = 90 en AD y CT: el orden de las regiones no depende de que tengan distinto n.
- **d, e.** El resultado de la Figura 2c con otros umbrales de «recableado» y con cada réplica AD por separado.

> **Figure S2. Calibration of the reference similarity and robustness of the main results.**
> **a**, Reference similarity: J between two networks inferred from two disjoint halves of the same group, as a function of the number of samples per network (n). Colours, regions; circles, AD; triangle, CT; small dots, 5 replicates; large dots, mean. Lines, fitted model J = a_group + b·n (least squares, one level per group and a common slope b, estimated from DLPFC AD, the only group measured at several n); solid over the measured n, dotted up to the n at which the line gives J_ref(n) for the rewiring index. A logarithmic model, a + b·log(n), was rejected by a lack-of-fit test (P = 10⁻⁴). With the slope of the single-n groups 20% lower or higher, the rewiring index ranged from 0.82 to 0.86 (HCN) and from 0.82 to 0.91 (PCC). **b**, Edge Jaccard index between AD and CT networks (J, without normalization by J_ref) for each region, with AD and CT networks of equal size. Dots, AD subsamples (10 per region); black, mean ± s.d. The registered prediction (TCX more rewired than CBE) tested on J with a two-sided Wilcoxon rank-sum test (p shown). **c**, Rewiring index with AD and CT both subsampled to n = 90 donors in the three ROSMAP regions (10 subsamples per region). Dots, subsamples; black, mean ± s.d. The region order matched that of Fig. 1b in 8 of 10 subsamples (mean Kendall τ = 0.87). **d**, Odds ratio of rewired × DE genes when rewired genes are defined as the top 5%, 10% or 20% by adjusted rewiring. Filled points, q < 0.05 (Benjamini–Hochberg across regions within each threshold). **e**, Odds ratio computed from each AD subsample alone (dots; top 10%), and from the rewiring averaged over the 10 subsamples (diamonds; main analysis, Fig. 2c). Dashed lines, no rewiring (index = 1) or no association (odds ratio = 1).

### Figura S3. SLC5A3 en las otras regiones

Regla `plot_figureS3`, con el mismo dibujo que la Figura 2d (`workflow/scripts/R/ego_plot.R`). Sin nombres de genes: hasta 105 vecinos no caben a 7 pt; la lista está en la tabla S4. Cada región tiene sus propios módulos, así que los colores no se comparan entre paneles. Muestra que el ejemplo de la Figura 2d no es exclusivo de HCN.

> **Figure S3. Neighbours of *SLC5A3* lost, kept and gained in AD in the other four regions.**
> Ego network of *SLC5A3* in **a**, DLPFC; **b**, PCC; **c**, TCX; and **d**, CBE, drawn as in Fig. 2d. Lost (left, blue): neighbour in the control network present in at most 2 of the 10 AD networks. Kept (top, grey): in the control network and in at least 8 of 10. Gained (right, red): absent from the control network and present in at least 8 of 10. Lost, kept and gained neighbours: DLPFC 75, 15, 15; PCC 70, 11, 14; TCX 50, 0, 22; CBE 22, 6, 26. Neighbours are grouped and coloured by their module in the control network of that region, labelled with its most significant GO Biological Process term; colours are not comparable between panels. Gene names are not shown; all neighbours are listed in Supplementary Table S4.

### Figura S4. Factores de transcripción

Regla `plot_figureS4`, a partir de `download_tfs`, `msviper` y `regulators_summary` (sección `regulators` de `config/config.yaml`). Era la propuesta de Figura 3; como no se sostuvo, pasó al suplemento.
- **Métodos:** 1,639 TF humanos (Lambert et al., 2018). Regulón = vecinos del TF en la red CT de la región, con el signo de la ρ de Spearman en CT. msVIPER con un nulo de 1,000 permutaciones de las etiquetas de las muestras. Actividad por muestra contra MMSE y Braak dentro de AD.
- **Resultados:** los TF no están enriquecidos entre los recableados (q ≥ 0.19). La actividad sigue a la expresión del propio TF (ρ = 0.84). Ningún TF cambia de actividad (q > 0.28). Solo DLPFC tiene TF asociados con la gravedad, todos débiles (|ρ| ≤ 0.25).

> **Figure S4. Transcription factors are not over-represented among rewired genes, and no transcription factor changes its regulon activity in AD.**
> **a**, Fraction of rewired genes (top 10% by adjusted rewiring) that are transcription factors (TFs; 1,639 human TFs from Lambert et al., 2018) (filled), compared with the fraction expected when rewired labels are shuffled within deciles of expression × degree (open). OR, odds ratio; q, Benjamini–Hochberg (BH) across regions. **b**, Change in regulon activity of each TF in AD (msVIPER normalized enrichment score, NES) against the change in its own expression (log2 fold change, AD vs control). The regulon of a TF is its set of neighbours in the control network of the region; mode of regulation, Spearman correlation in the control samples. Triangles, TFs differentially expressed in that region; labels, two TFs with the largest |NES| per region. **c**, msVIPER NES and P for every TF with at least 25 targets (798, 656, 621, 716 and 574 TFs in DLPFC, HCN, PCC, TCX and CBE). P comes from a null model of 1,000 permutations of the AD and control sample labels. No TF reached q < 0.05 (BH within region). Labels, three TFs with the lowest P per region. **d**, Within AD donors, Spearman correlation between the VIPER activity of each TF in each sample (expression scaled to the control samples) and the disease severity of its donor: Mini-Mental State Examination (MMSE) at the last visit and Braak stage in ROSMAP; Braak stage in Mayo. One dot per TF; red, q < 0.05 (BH within region and variable). **e**, Activity of THYN1, the TF most correlated with MMSE in DLPFC, against MMSE in the AD donors of DLPFC. Line, least-squares fit with 95% confidence band; ρ, Spearman correlation. Full results in Supplementary Table S5.

## Tablas suplementarias

Solo las que sostienen una figura o un número del texto. Los archivos están en `results/`.

| Tabla | Sostiene | Archivo |
|---|---|---|
| S1. Demografía | Figura S1 | `demographics/demographics_table.tsv` |
| S2. Rewiring por gen | Figuras 1g, 2a, 2c | `genes/rewiring_genes.tsv` |
| S3. Módulos de CT y sus términos GO | Figura 2b | `modules/modules.tsv`, `modules/{región}_go.tsv` |
| S4. Vecinos de SLC5A3 | Figuras 2d, 2e y S3 | `modules/example_neighbors.tsv` |
| S5. Factores de transcripción | Figura S4 | `regulators/regulators.tsv`, `regulators/tf_rewiring.tsv`, `regulators/tf_clinical.tsv` |

> **Supplementary Table S1. Demographics of the AD and control groups.** For each cohort, region and diagnosis: number of samples and donors, percentage of women, median age at death, percentage aged 90 or more, percentage of APOE ε4 carriers, median RIN and median PMI. P values compare AD and CT within each region (sex, age group and number of APOE ε4 alleles, Fisher's exact test; RIN and PMI, Wilcoxon rank-sum test).

> **Supplementary Table S2. Gene-level rewiring in each region.** One row per gene and region (18,859 genes in ROSMAP; 19,332–19,403 in Mayo). Gene identifier and symbol; degree in the CT network and mean degree in the 10 AD networks; change of neighbours (1 − Jaccard index of neighbours, AD vs CT, mean of the 10 AD networks); gene-level noise (change of neighbours between disjoint halves of the AD group; ROSMAP only); adjusted rewiring (residual of change of neighbours on noise, log mean degree and mean expression); rewired (top 10% by adjusted rewiring); number of AD subsamples in which the gene is in the top 10%, and robust rewired (at least 8 of 10); differential expression (log2 fold change, adjusted P, DE class).

> **Supplementary Table S3. Gene modules of the control networks and their Gene Ontology terms.** One row per module (Leiden community of the CT network with at least 50 genes): size; most significant GO Biological Process term and its adjusted P; cohesion in the CT network and in the AD networks; cohesion relative to chance, its P and q (ROSMAP only); number of rewired genes, expected number, odds ratio and P. A second sheet lists every significant GO term of each module (gene ratio, background ratio, P, adjusted P).

> **Supplementary Table S4. Neighbours of *SLC5A3* in each region.** One row per neighbour of *SLC5A3* in the CT network or in at least one AD network, per region: neighbour gene, class (lost, kept, gained, or unclassified when the edge is present in 3–7 of the 10 AD networks or absent from CT and present in fewer than 8), presence in the CT network, number of the 10 AD networks in which the edge is present, and CT module of the neighbour.

> **Supplementary Table S5. Transcription factor analyses.** Sheet 1, enrichment of TFs among rewired and robust rewired genes per region (odds ratio, permutation P, q). Sheet 2, msVIPER results per TF and region: regulon size, NES, P, q, DNA-binding domain, differential expression of the TF and its adjusted rewiring. Sheet 3, Spearman correlation between TF activity and disease severity (MMSE, Braak) within AD donors: n, ρ, P, q.

## Formato de figuras

Guía de artwork de OUP:
- Todo el texto en Arial, a 7 pt o más. La regla `install_fonts` baja Arial a `resources/fonts` y va incrustada en los PDF; `theme_pub.R` se detiene si falta.
- Líneas de 0.25 a 1 pt.
- Sin amarillo ni colores pálidos. La clase de un vecino en los ego networks se lee por su posición y la leyenda, no solo por el color.
- PDF vectorial; el panel 1a es una imagen a 600 dpi.
- Ancho de las figuras: 89, 120 o 183 mm.

## Pendiente

1. **Revista objetivo:** confirmar los anchos de columna y el número de figuras.
2. **Tablas S2–S5:** armarlas como hojas de Excel. A la tabla S4 le falta la columna de símbolo del gen (hoy solo tiene el Ensembl ID) y el módulo de CT de cada vecino.

## Decisiones tomadas

- **Dos figuras principales.** La Figura 3 de reguladores se descartó (2026-12-08) y sus análisis pasaron a la Figura S4.
- **Sin redes nuevas.** La referencia de cohesión de los módulos sale de las mitades AD de la curva de J_ref, no de mitades CT, que habrían pedido 60 redes. Mayo queda sin referencia.
- **Mayo sin índice de rewiring:** se compara con la J directa, porque sus grupos son muy chicos para tener mitades.
- **Enriquecimiento funcional** solo por módulo de CT (GO BP).
- **Genes de riesgo de AD:** se quitaron del pipeline (2026-12-08). Con los 55 genes de los 42 loci nuevos de Bellenguez et al. (2022) no había enriquecimiento en ninguna región (q = 1).
- **Validación con redes simuladas:** prueba interna del código, sin figura.
- **Hubs: análisis exploratorio** (2026-12-09). Se siguen calculando (regla `hubs`, `genes/hubs_*.tsv`), pero no van en el paper: de ~190 hubs de CT solo 6–19 siguen siendo hubs en AD, y sin una referencia entre redes del mismo grupo esa pérdida puede ser ruido de muestreo. En ROSMAP no se asocian con el DE (q ≥ 0.15). Para rescatarlos haría falta medir cuántos hubs cambian entre las mitades disjuntas.
- **Sin red consenso ni control de densidad por top-k enlaces:** ningún análisis los usa, y las Figuras 1e–f muestran la densidad.
