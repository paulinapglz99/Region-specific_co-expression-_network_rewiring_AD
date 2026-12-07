# Diseño del paper

> Propuesta. Los resultados todavía no existen: todo lo que dice "esperamos" es una hipótesis, y la sección "Si los resultados no salen como esperamos" dice qué cambia en cada caso. Los análisis se refieren a `docs/experimental_design.md`.

## Aportación biológica

1. **El cambio en la coordinación génica de AD depende de la región.** Comparar redes entre regiones está sesgado por el tamaño de muestra: con más personas se detectan más enlaces. Por eso, hasta ahora no se ha podido decir con rigor qué región se recablea más. Este trabajo compara el rewiring AD vs CT entre cinco regiones con el n igualado y contra una referencia de cuánto se parecen dos redes sin diferencia biológica (J_ref).
2. **Una predicción registrada sobre la vulnerabilidad regional**, antes de inferir las redes: TCX tiene más rewiring que CBE. La predicción no se cumplió (la J de TCX es mayor que la de CBE, Figura 1b) y se reporta así: el rewiring no sigue el orden de vulnerabilidad esperado. La región más recableada de ROSMAP es HCN, subcortical.
3. **La red detecta genes que la expresión diferencial no ve:** genes que no cambian de nivel en AD, pero sí cambian de vecinos en la red. Además, se describe qué hubs se ganan o se pierden en cada región y si son genes DE.

**Aportación metodológica de apoyo:** un marco para comparar redes de co-expresión entre grupos con distinto n:
- n igualado;
- curva de J de referencia validada en grupos independientes;
- índice de rewiring;
- una sola prueba para cruzar conjuntos de genes, que controla la expresión (y el grado) y no supone genes independientes;
- validación con redes simuladas con respuesta conocida (prueba interna: no va como figura; se agrega si un revisor la pide).

Se presenta como lo que hace posible el resultado biológico, no como el resultado principal.

## Resultado principal

**Hipótesis:** la magnitud del rewiring AD vs CT difiere entre regiones del cerebro después de controlar el tamaño de muestra, la proporción de sexos y qué donantes se eligen. Además, la región que se afecta antes en AD (TCX) tiene más rewiring que la región preservada (CBE).

En una frase, para el abstract: *"El rewiring de las redes de co-expresión en AD es específico de región y afecta a genes cuyo nivel de expresión no cambia."*

Esta frase solo se puede escribir si los análisis 1, 4 y 6 salen en la dirección esperada. Si no, ver "Si los resultados no salen como esperamos".

## Historia: secuencia de resultados

Cada paso responde una pregunta que deja abierto el anterior.

| # | Pregunta | Qué mostramos | Análisis | Figura |
|---|---|---|---|---|
| 0 | ¿Qué se compara? | Cinco regiones, una red CT y diez redes AD por región, comparadas con la J | 1 | 1a |
| 1 | ¿Se pueden comparar redes de regiones con distinto n? | No directamente: J sube con n aunque no haya diferencia biológica. Medimos esa dependencia (J_ref: una recta por grupo con pendiente común) en ROSMAP | 3 | S2a |
| 2 | ¿Cuánto rewiring hay en cada región? | Índice de rewiring por región de ROSMAP, con el n igualado; Mayo con la J directa | 1, 3 | 1b, 1c |
| 3 | ¿Esto es biología de AD o ruido? | La predicción registrada (TCX más recableado que CBE), probada con la J directa | 6 | 1c |
| 4 | ¿Qué cambia en la estructura de la red, además de los enlaces? | Grado, comunidades y densidad; genes recableados compartidos entre regiones | 1, 4 | 1d–1g |
| 5 | ¿Los genes que se recablean son los genes DE? | En parte sí y en parte no. Hay genes recableados que no son DE | 4 | 2a |
| 6 | ¿Qué hacen los genes que solo detecta la red? | Sus funciones (enriquecimiento GO) | 4 | 2b |
| 7 | ¿Los hubs que cambian son DE? | Hubs compartidos, ganados y perdidos por región, contra el DE | 5 | 2c |

Pasos 0–4 → **Figura 1** · pasos 5–7 → **Figura 2**. La curva de calibración J_ref (análisis 3), la robustez (análisis 2, sensibilidad al umbral, estabilidad entre réplicas) y los genes de riesgo (análisis 7) van al suplemento.

**Dónde están las figuras.** Cada figura tiene su carpeta en `results/figures/` (por ejemplo `results/figures/figure1/`), con la figura completa (`figure1.pdf`) y un archivo por panel (`1a.pdf`, `1b.pdf`…), en PDF y JPEG. El panel 1a está hecho a mano: su original es `docs/figures/figure1a.pdf` (versionado), y el pipeline lo inserta en la Figura 1 y lo copia a la carpeta como `1a.pdf`. Para cambiarlo, se edita el original y se vuelve a correr el pipeline.

Los pies de figura son una propuesta en inglés, como el texto de las figuras, con los números de los resultados de la corrida completa (2026-12-02).

## Figura 1. El rewiring de las redes de co-expresión en AD es específico de región

**Mensaje:** con una comparación justa entre regiones, AD recablea las redes de forma distinta en cada región.

Se genera con la regla `plot_network_metrics`. El panel a está hecho a mano (`docs/figures/figure1a.pdf`) y la regla lo inserta en la figura como imagen.

### Paneles

Los paneles no llevan título: lo que muestra cada uno va en el pie de figura. La curva de J_ref(n) está en la Figura S2a. Fila de arriba: a | b sobre c. Fila de abajo: d | e sobre f | g.

**a. Regiones del estudio (hecho a mano, `docs/figures/figure1a.pdf`).** Vista lateral de un cerebro con las regiones de la cara lateral (DLPFC, TCX y CBE) y, a la izquierda, una vista medial con las otras dos: el PCC, en la parte posterior del giro cingulado, y la cabeza del núcleo caudado (HCN), subcortical. Cada región lleva el color que tiene en el resto de las figuras (`COL_REGION` en `theme_pub.R`). Le muestra al lector qué regiones se comparan, dónde están y que no todas son corteza.

> **HCN es la cabeza del núcleo caudado.** En los datos de AMP-AD se llama `ACC`, pero no es corteza cingulada anterior (ver `docs/experimental_design.md`, sección Expresión). El pipeline conserva el código `ACC` y las figuras muestran HCN.

**b. Índice de rewiring en ROSMAP (panel principal).** J(AD, CT) / J_ref(n), una fila por región, ordenadas por el promedio (abajo, la más recableada). Un punto por réplica AD (10 por región), con el promedio y su desviación estándar en negro. Línea punteada en 1: AD y CT se parecen tanto como dos redes del mismo grupo (sin rewiring). **Cómo se lee:** cuanto más a la izquierda de 1, más rewiring.

**c. J directa en Mayo.** J(AD, CT) de TCX y CBE, con el mismo formato que b. Mayo no tiene J_ref (análisis 3), y sus n son casi iguales (68 y 65). A la derecha, la p de Wilcoxon de TCX vs CBE. **Cómo se lee:** cuanto más a la izquierda, más rewiring, pero solo comparando TCX con CBE: la J directa no se compara con el índice ni con otras regiones.

**d. Estructura de las redes, AD contra CT.** Correlación de Spearman del grado (x; ¿los genes muy conectados en CT lo siguen siendo en AD?) contra la NMI de las comunidades de Leiden (y; ¿los genes se agrupan igual?). Un punto por réplica AD, el promedio como punto grande y una elipse normal del 68% por región. **Cómo se lee:** cuanto más abajo a la izquierda, más cambia AD la estructura de la red, no solo enlaces sueltos.

**e, f. Densidad de las redes, ROSMAP (e) y Mayo (f).** Grado medio de la red CT (azul) y de las 10 redes AD (rojo), con una flecha de CT al promedio de AD. Mismo eje x en los dos paneles y mismo orden de filas que b y c. **Cómo se lee:** una flecha corta indica densidades parecidas, así que las diferencias de b–d no se deben a que una red tenga más enlaces; una flecha larga (TCX y CBE) indica que J debe leerse con cuidado.

**g. Solapamiento de genes recableados robustos entre regiones.** Diagonal: genes recableados robustos de cada región. Triángulo inferior: genes compartidos por cada par, coloreados por el odds ratio de Fisher (OR < 1 en blanco), con asterisco si q < 0.05. **Cómo se lee:** celdas más oscuras indican pares de regiones que recablean los mismos genes más de lo esperado. En ROSMAP el rewiring se ajusta por el ruido de cada gen y en Mayo no, así que los pares entre cohortes comparan listas hechas con criterios distintos.

### Pie de figura propuesto

> **Figure 1. Alzheimer's disease rewires gene co-expression networks in a region-specific manner.**
> **a**, Brain regions studied in two cohorts: ROSMAP (dorsolateral prefrontal cortex, DLPFC; posterior cingulate cortex, PCC; head of the caudate nucleus, HCN) and Mayo (temporal cortex, TCX; cerebellum, CBE). Left, medial view; right, lateral view. Colours identify regions in all panels. In each region, one co-expression network was inferred from all control (CT) donors and ten from random subsamples of AD donors of the same size and sex ratio (n = 141, 94, 99, 68 and 65 for DLPFC, HCN, PCC, TCX and CBE). **b**, Rewiring index, J(AD, CT) / J_ref(n), in ROSMAP, where J is the edge Jaccard index and J_ref(n) the J expected between two networks of the same group with n donors (Supplementary Fig. S2a). Dashed line, no rewiring; values further left indicate more rewiring. **c**, Edge Jaccard index J(AD, CT) in Mayo, where no reference could be estimated; lower values indicate more rewiring. P, two-sided Wilcoxon rank-sum test. TCX networks have three more donors than CBE networks, which alone raises J by ~0.0018. In **b** and **c**: small dots, AD subsamples; large dot and black bar, mean ± s.d.; regions ordered by mean. **d**, Similarity of network structure between each AD network and the CT network of its region, over genes with edges in both: Spearman correlation of gene degree (x) and normalized mutual information (NMI) of Leiden communities (y). Small dots, AD subsamples; large dot, mean; ellipse, 68% normal ellipse. Lower values indicate larger changes in hubs and modules. **e**, **f**, Mean degree of the CT network (blue) and of the AD networks (red; small dots, subsamples; large dot, mean) in ROSMAP (**e**) and Mayo (**f**); arrows go from CT to the AD mean. Long arrows indicate density differences between AD and CT, under which J must be read with care. **g**, Overlap of robust rewired genes (top 10% by adjusted rewiring in at least 8 of 10 AD subsamples) between regions. Diagonal, robust rewired genes per region; lower triangle, shared genes, coloured by the odds ratio of Fisher's exact test over genes analysed in both regions (odds ratios below 1 in white); asterisk, q < 0.05 (Benjamini–Hochberg across the 10 pairs). Rewiring was adjusted for gene-level noise in ROSMAP but not in Mayo.

## Figura 2. La red detecta cambios que la expresión diferencial no ve

**Mensaje:** el rewiring y la expresión diferencial se solapan solo en parte. Los genes recableados que no son DE tienen funciones propias, y los hubs que cambian se comparan con el DE en cada región.

Se genera con la regla `plot_networks_de`.

### Paneles

**a. Genes recableados: ¿son DE?** Una barra por región, agrupadas por estudio. Cada barra son los genes recableados de la región (el 10% con mayor rewiring ajustado), divididos en DE ("rewired and DE", rojo) y no DE ("rewired only", azul). Línea negra: la fracción DE esperada por azar entre genes con la misma expresión y el mismo grado. Encima de cada barra, el odds ratio (OR), con un asterisco si q < 0.05. Sin título ni subtítulo: la explicación va en el pie de figura. **Cómo se lee:** todas las barras suman 100% por definición; lo que importa es si la parte roja queda por encima de la línea negra (los recableados son DE más de lo esperado, OR > 1). La parte azul son los genes que la red detecta y el DE no. La línea del esperado es necesaria porque el número de genes DE cambia mucho entre regiones.

**b. Funciones de los genes "solo recableados".** Términos de GO Biological Process sobrerrepresentados entre los genes recableados que no son DE: los 3 más significativos de cada región, solo en las regiones con algún término con q < 0.05. Un bloque por región; cada barra es un término, con largo −log10(q) y el número de genes al final. Los nombres largos se parten en dos líneas. **Cómo se lee:** qué procesos cambian su coordinación en AD sin cambiar su nivel de expresión, y en qué regiones aparecen.

**c. Hubs que cambian: ¿son DE?** Tres facetas: hubs compartidos, ganados en AD y perdidos en AD. En cada una, por región: el porcentaje de hubs que son DE (punto lleno) contra el esperado por azar entre genes con la misma expresión (círculo vacío). Encima, el número de hubs, y un asterisco si q < 0.05. Sin título ni subtítulo: la explicación va en el pie de figura. **Cómo se lee:** una línea larga entre el círculo vacío y el punto lleno indica que ese tipo de hub es DE más (o menos) de lo esperado.

### Pie de figura propuesto

> **Figure 2. Network rewiring and differential expression capture partly different genes.**
> **a**, Rewired genes of each region (top 10% by adjusted rewiring), split into differentially expressed (DE; red) and not DE (blue). Rewiring of a gene was measured as 1 − Jaccard index between its neighbors in AD and in CT, averaged over the 10 AD networks, for genes with at least 5 neighbors, and adjusted for gene degree and mean expression (residuals of a linear model). DE genes: adjusted P < 0.05 and |fold change| > 1.2 in AD vs CT. Black line, DE fraction expected by chance for genes of the same expression and degree. Numbers above the bars, odds ratio of rewired × DE; asterisk, q < 0.05 (Benjamini–Hochberg-adjusted P across regions from 1,000 permutations of the DE labels within deciles of mean expression and degree). **b**, Gene Ontology Biological Process terms over-represented among rewired, not DE genes: top 3 per region, in the regions with at least one term at q < 0.05 (universe, genes that passed the degree filter; q, Benjamini–Hochberg-adjusted P within region). Bar length, −log10(q); number, genes in the term. **c**, Fraction of DE genes among shared hubs, hubs gained in AD and hubs lost in AD (filled), and the fraction expected by chance for genes of the same expression (open). Hubs, top 1% of genes by PageRank; AD hub, hub in at least 8 of the 10 AD networks; not hub in AD, hub in at most 2. Numbers, hubs of each type; asterisk, q < 0.05 (permutation test as in a, within expression deciles; Benjamini–Hochberg across regions and hub types).

## Figuras suplementarias

### Figura S1. Demografía de los grupos

Se genera con la regla `plot_demographics`, en `results/figures/figureS1/`. Una columna de facetas por región, agrupadas por estudio; en cada una, CT y AD.

**Paneles:**
- **a.** Número de donantes por grupo.
- **b.** Proporción de mujeres y hombres.
- **c.** Edad al morir, en tres grupos (< 80, 80–89 y 90+ años).
- **d.** Número de alelos APOE ε4 (0, 1 o 2).
- **e.** Integridad del RNA (RIN), un punto por muestra con su caja.
- **f.** Intervalo post mortem (horas), igual que e.
- **g.** Combinaciones de regiones muestreadas por donante (gráfica UpSet), por estudio: cuántos donantes tienen muestra en cada combinación de regiones.

**Para qué sirve:** muestra que AD y CT difieren en sexo y edad (por eso el submuestreo iguala la proporción de sexos), que Mayo tiene grupos más chicos que ROSMAP, y que las regiones de un estudio comparten parte de los donantes.

> **Figure S1. Demographics of the AD and control groups.**
> For each region and diagnosis: **a**, number of donors; **b**, sex; **c**, age at death (ages of 90 or more are censored as 90+); **d**, number of APOE ε4 alleles; **e**, RNA integrity number (RIN); **f**, post-mortem interval (PMI). Dots, samples; boxes, median and interquartile range. **g**, Number of donors with samples in each combination of regions, per cohort. Data from the AMP-AD RNA-seq Harmonization Study (ROSMAP and Mayo); AD and CT as defined in the harmonized metadata.

### Figura S2. Calibración y robustez de los resultados principales

Se genera con la regla `plot_figureS2`, en `results/figures/figureS2/`. Junta los paneles que dejan `plot_network_metrics` (a–c: la curva J_ref y la robustez del índice de rewiring de la Figura 1) y `plot_networks_de` (d y e: la robustez de la comparación entre rewiring y DE de la Figura 2). Los paneles no llevan título: lo que muestra cada uno va en el pie de figura.

**a. Curva de J de referencia, J_ref(n).** Eje X: n (personas por red). Eje Y: J entre dos redes hechas con dos mitades del mismo grupo, sin ninguna persona en común. Un color por región y una forma por diagnóstico (círculo AD, triángulo CT); las 5 réplicas como puntos chicos y su promedio como punto grande. Grupos: DLPFC AD (n = 60, 100 y 140), DLPFC CT (70), HCN AD (85) y PCC AD (75). Líneas: el modelo J(A, B) = a_grupo + b · n, una recta por grupo con la misma pendiente; continua en los n medidos y punteada hasta el n donde se usa como J_ref (HCN 94, PCC 99). La pendiente sale de DLPFC AD, el único grupo con varios n. **Para qué sirve:** muestra que J sube con n aunque no haya ninguna diferencia biológica, que cada grupo tiene su propio nivel, y de dónde sale el denominador del índice de la Figura 1b.

**b. J directa AD vs CT en las 5 regiones**, sin dividir entre J_ref. Un punto por réplica, con el promedio y su desviación estándar; encima de TCX y CBE, la p de Wilcoxon de la predicción registrada. **Para qué sirve:** muestra los valores de J antes de normalizar; las regiones con más personas (DLPFC) tienen J más alta, que es lo que corrige el índice.

**c. Índice de rewiring con n = 90 en todas las redes** (análisis 2), solo en las 3 regiones de ROSMAP. Un punto por réplica, con el promedio y su desviación estándar en negro; línea punteada en 1. En cuántas de las 10 réplicas el orden de las regiones es el mismo que en la Figura 1b, y la τ de Kendall promedio, van en el pie de figura (la regla las escribe en su log). **Para qué sirve:** comprueba que el orden de las regiones no depende de que cada región tenga un n distinto. Con n = 90 casi no hay extrapolación de J_ref (DLPFC 0, HCN 5, PCC 15 personas).

**d. Otras definiciones de "recableado".** El OR de recableados × DE cuando "recableado" es el top 5%, 10% o 20%. Una línea por región; punto lleno si q < 0.05. **Para qué sirve:** comprueba que el resultado de la Figura 2a no depende del umbral de 10% elegido.

**e. Cada réplica AD por separado.** El OR de cada una de las 10 réplicas AD (puntos), calculado con el rewiring de esa réplica sola, junto al OR del promedio de las 10, que es la prueba principal (rombo). **Para qué sirve:** comprueba que el resultado no depende de qué donantes AD salieron en el sorteo.

> **Figure S2. Calibration of the reference similarity and robustness of the main results.**
> **a**, Reference similarity: J between two networks inferred from two disjoint halves of the same group, as a function of the number of samples per network (n). Colours, regions; circles, AD; triangle, CT; small dots, 5 replicates; large dots, mean. Lines, fitted model J = a_group + b·n (least squares, one level per group and a common slope b, estimated from DLPFC AD, the only group measured at several n); solid over the measured n, dotted up to the n at which the line gives J_ref(n) for the rewiring index. A logarithmic model, a + b·log(n), was rejected by a lack-of-fit test (P = 10⁻⁴). With the slope of the single-n groups 20% lower or higher, the rewiring index ranged from 0.82 to 0.86 (HCN) and from 0.82 to 0.91 (PCC). **b**, Edge Jaccard index between AD and CT networks (J, without normalization by J_ref) for each region, with AD and CT networks of equal size. Dots, AD subsamples (10 per region); black, mean ± s.d. The registered prediction (TCX more rewired than CBE) tested on J with a two-sided Wilcoxon rank-sum test (p shown). **c**, Rewiring index with AD and CT both subsampled to n = 90 donors in the three ROSMAP regions (10 subsamples per region). Dots, subsamples; black, mean ± s.d. The region order matched that of Fig. 1b in 8 of 10 subsamples (mean Kendall τ = 0.87). **d**, Odds ratio of rewired × DE genes when rewired genes are defined as the top 5%, 10% or 20% by adjusted rewiring. Filled points, q < 0.05 (Benjamini–Hochberg across regions within each threshold). **e**, Odds ratio computed from each AD subsample alone (dots; top 10%), and from the rewiring averaged over the 10 subsamples (diamonds; main analysis, Fig. 2a). Dashed lines, no rewiring (index = 1) or no association (odds ratio = 1).

## Tablas suplementarias

| # | Contenido | Archivo |
|---|---|---|
| T1 | Genes recableados robustos por región (top 10% en ≥ 8 de 10 réplicas), ordenados por rewiring ajustado: los genes con más rewiring | `rewiring_robust.tsv` |
| T2 | Términos GO completos de los genes "solo recableados" | `rewiring_go.tsv` |
| T3 | Lista de hubs ganados y perdidos por región | `hubs_genes.tsv` |
| T4 | Genes de riesgo de AD (análisis 7): pruebas contra recableados y hubs, y tabla por gen y región | `risk_genes_tests.tsv`, `risk_genes_table.tsv` |

**Validación con redes simuladas** (`planted`: control positivo; `null`: control negativo, con AD = CT). Es una prueba interna del código y no va como figura. Sus resultados están en `results/simulated/{planted,null}/` y se agregan al suplemento solo si un revisor los pide.

## Si los resultados no salen como esperamos

| Resultado | Qué cambia en el paper |
|---|---|
| El índice es ≈ 1 en todas las regiones (no hay rewiring) | El mensaje pasa a ser que AD cambia el nivel de expresión pero no la coordinación entre genes. La Figura 1 sigue igual. La Figura 2 se reduce a mostrar que los genes recableados no se distinguen de los demás |
| Hay rewiring, pero igual en todas las regiones | El mensaje pasa a ser que el rewiring de AD es común a todo el cerebro |
| No se cumple TCX > CBE | Se reporta igual (la predicción está registrada). La discusión trata por qué el rewiring no sigue la vulnerabilidad, por ejemplo por la composición celular |
| Rewiring y DE se solapan casi por completo | La red no añade información sobre qué genes cambian. La aportación se queda en la comparación entre regiones (Figura 1) |
| No hay términos GO significativos en los "solo recableados" | El panel 2b se reemplaza por la tabla de esos genes en el suplemento |
| No hay enriquecimiento de genes de riesgo | Se reporta la tabla descriptiva (T4) y el bajo poder de la prueba |

## Decisiones pendientes

1. **Revista objetivo:** define el número de figuras, el tamaño de los paneles y cuánto va al suplemento.

## Decisiones tomadas

- **Enfoque:** biología primero, con el marco metodológico como apoyo.
- **Enriquecimiento funcional:** GO Biological Process (`config/config.yaml`, `go`).
- **Genes de riesgo:** solo los 55 genes de los 42 loci nuevos de Bellenguez et al. (2022); los 33 loci ya conocidos no se incluyen.
- **Red consenso:** se quitó del diseño, porque ningún análisis la usa.
- **Control de densidad (J con los top-k enlaces):** se quitó del diseño. Las redes que se comparan tienen el mismo n, y el grado medio de AD y CT se muestra en las Figuras 1e y 1f.
- **Validación con redes simuladas:** prueba interna, sin figura en el paper.
- **Esquema del estudio en la Figura 1:** sí, como panel 1a, hecho a mano (`docs/figures/figure1a.pdf`).
