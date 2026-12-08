# Diseño del paper

> Propuesta. Los resultados todavía no existen: todo lo que dice "esperamos" es una hipótesis, y la sección "Si los resultados no salen como esperamos" dice qué cambia en cada caso. Los análisis se refieren a `docs/experimental_design.md`.

## Aportación biológica

1. **El cambio en la coordinación génica de AD depende de la región.** Comparar redes entre regiones está sesgado por el tamaño de muestra: con más personas se detectan más enlaces. Por eso, hasta ahora no se ha podido decir con rigor qué región se recablea más. Este trabajo compara el rewiring AD vs CT entre cinco regiones con el n igualado y contra una referencia de cuánto se parecen dos redes sin diferencia biológica (J_ref).
2. **Una predicción registrada sobre la vulnerabilidad regional**, antes de inferir las redes: TCX tiene más rewiring que CBE. La predicción no se cumplió (la J de TCX es mayor que la de CBE, Figura 1c) y se reporta así: el rewiring no sigue el orden de vulnerabilidad esperado. La región más recableada de ROSMAP es HCN, subcortical.
3. **Qué se recablea.** Un núcleo de genes se recablea en varias regiones de ROSMAP. Los módulos de genes de CT no se desarman en AD más de lo que da el azar: los genes recableados cambian de vecinos dentro de módulos que siguen existiendo, y se concentran en algunos (sinapsis, mielina, metabolismo). La mayoría de los genes recableados no son DE, aunque en ROSMAP se solapan con el DE más de lo esperado.

**Aportación metodológica de apoyo:** un marco para comparar redes de co-expresión entre grupos con distinto n:
- n igualado;
- curva de J de referencia validada en grupos independientes;
- índice de rewiring;
- una sola prueba para cruzar conjuntos de genes, que controla la expresión (y el grado) y no supone genes independientes;
- validación con redes simuladas con respuesta conocida (prueba interna: no va como figura; se agrega si un revisor la pide).

Se presenta como lo que hace posible el resultado biológico, no como el resultado principal.

## Resultado principal

**Hipótesis:** la magnitud del rewiring AD vs CT difiere entre regiones del cerebro después de controlar el tamaño de muestra, la proporción de sexos y qué donantes se eligen. Además, la región que se afecta antes en AD (TCX) tiene más rewiring que la región preservada (CBE).

En una frase, para el abstract: *"El rewiring de las redes de co-expresión en AD es específico de región, no desarma los módulos de genes sino que cambia los vecinos de genes dentro de ellos, y afecta sobre todo a genes cuyo nivel de expresión no cambia."*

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
| 5 | ¿Qué genes se recablean en varias regiones? | El núcleo compartido: genes recableados robustos en 3 o más regiones | 4 | 2a |
| 6 | ¿AD desarma módulos enteros de genes? | No más que el azar; los genes recableados se concentran en algunos módulos, con nombre por su término GO | 4 y módulos | 2b |
| 7 | ¿Los genes que se recablean son los genes DE? | La mayoría no, pero en ROSMAP se solapan con el DE más de lo esperado | 4 | 2c |

Pasos 0–4 → **Figura 1** · pasos 5–7 → **Figura 2**. La curva de calibración J_ref (análisis 3), la robustez (análisis 2, sensibilidad al umbral, estabilidad entre réplicas), los hubs (análisis 5) y los genes de riesgo (análisis 7) van al suplemento.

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

## Figura 2. Qué se recablea

**Mensaje:** el rewiring de AD no desarma los módulos de genes. Cambia los vecinos de genes sueltos dentro de módulos que siguen existiendo, y se concentra en algunos de ellos (sinapsis, mielina, metabolismo). Hay un núcleo de genes recableados en varias regiones de ROSMAP, y la mayoría de los genes recableados no son DE.

Se genera con la regla `plot_figure2`, a partir de `rewiring_genes.tsv` y `rewiring_tests.tsv` (análisis 4) y de `results/modules/modules.tsv` (reglas `ct_modules`, `module_go` y `module_summary`). No usa redes nuevas: los módulos salen de las redes matched y su referencia de las mitades AD de la curva de J_ref.

### Paneles

Los paneles no llevan título ni nombres de cohorte: lo que muestra cada uno va en el pie de figura, y ROSMAP y Mayo se separan con un espacio entre columnas. Izquierda: a. Derecha: b sobre c.

**a. Núcleo compartido.** Los genes recableados robustos (top 10% en ≥ 8 de las 10 réplicas AD) en 3 o más regiones (`modules: core_min_regions`): 27 genes. Una columna por región; el cuadro lleva el color de la región donde el gen es recableado, y un punto negro si además es DE ahí. Arriba los genes recableados en más regiones. **Cómo se lee:** qué genes cambian de vecinos en varias regiones a la vez. Casi todos son de ROSMAP (DLPFC, HCN y PCC), cuyas regiones comparten donantes (Figura S1g).

**b. Módulos de CT: ¿se desarman en AD?** Una fila por módulo (comunidad de Leiden de la red CT con ≥ 50 genes; 9 a 12 por región), con el nombre de su término GO BP más significativo (dos módulos de una región con el mismo término se numeran). La † marca los módulos cuyo término no llega a q < 0.05.
- **Color:** cohesión del módulo en AD comparada con el azar. Cohesión = de los enlaces que tocan a los genes del módulo, la fracción con los dos extremos dentro del módulo. Lo observado es cuánta cohesión conserva el módulo al pasar de la red CT a cada red AD. El azar es cuánta conserva un módulo al pasar de una mitad AD de la curva a la otra (dos redes del mismo grupo, sin donantes en común), ajustado por tamaño del módulo. 1 (blanco) = igual que por azar; rojo = se desarma más; azul = se mantiene mejor. Borde negro si q < 0.05. Mayo no tiene mitades: gris.
- **Punto:** odds ratio de genes recableados (top 10%) dentro del módulo, con la prueba por estratos de expresión y grado del análisis 4; lleno si q < 0.05.

**Cómo se lee:** una celda roja con borde es un módulo que AD desarma; un punto grande y lleno, un módulo donde se concentran los genes recableados.

**c. Genes recableados y DE.** Por región, el % de genes DE entre los recableados (top 10%; punto de color) contra el % esperado entre genes de expresión y grado parecidos (círculo blanco); asterisco si q < 0.05. Mayo desvanecido: su rewiring no tiene la corrección por ruido. **Cómo se lee:** punto a la derecha del círculo = los recableados son DE más de lo esperado.

### Resultados (corrida del 2026-12-07)

- **a.** 27 genes recableados robustos en 3 o más regiones, casi todos en DLPFC, HCN y PCC a la vez; SLC5A3 y JADE2 también en TCX. Pocos son DE.
- **b.** Ningún módulo pierde ni gana cohesión más que por azar (q ≥ 0.74 en las 31 pruebas de ROSMAP). Los genes recableados se concentran en sinapsis (HCN, OR 2.1), mielina («ensheathment of neurons»: PCC 2.4, HCN 1.6), catabolismo (DLPFC 1.7) y fosforilación oxidativa (PCC 1.4), y faltan en traducción (HCN 0.42, DLPFC 0.36) y en el módulo grande de PCC (olfato, 0.33). Comprobación en DLPFC con mitades CT (n = 70): ordenan los módulos parecido (ρ = 0.78), pero su n es la mitad del de las redes AD vs CT, así que no sirven como referencia.
- **c.** ROSMAP: DE entre recableados contra esperado, DLPFC 5.9% vs 2.8% (OR 1.74), HCN 6.6% vs 3.8% (1.96), PCC 7.3% vs 4.8% (1.25), todos q < 0.01. Más del 90% de los recableados no son DE. Mayo, sin corrección por ruido: por debajo de lo esperado (TCX 27.9% vs 31.5%, CBE 16.7% vs 18.9%); no se interpreta.

### Pie de figura propuesto

> **Figure 2. AD rewiring changes the neighbours of genes within gene modules that hold together.**
> **a**, Genes robustly rewired (top 10% by adjusted rewiring in at least 8 of 10 AD subsamples) in at least three regions. Coloured tile, robustly rewired in that region; black dot, also differentially expressed (DE; adjusted P < 0.05 and |fold change| > 1.2). Rewiring of a gene, 1 − Jaccard index between its neighbours in AD and in CT, averaged over the 10 AD networks and adjusted for degree, mean expression and, in ROSMAP, gene-level noise. **b**, Gene modules of the CT network of each region (Leiden communities with at least 50 genes), labelled with their most significant Gene Ontology Biological Process term (dagger, q ≥ 0.05). Colour, cohesion of the module in AD relative to chance: cohesion is the fraction of the edges touching module genes that stay within the module; the transfer of cohesion from the CT network to each AD network was compared with the transfer between two disjoint halves of the AD group (5 pairs; 105–112 reference modules per region), adjusted for module size (log-linear fit); 1, as expected by chance; grey, no reference (Mayo). No module differed from chance (Benjamini–Hochberg q ≥ 0.74). Dots, odds ratio of rewired genes (top 10%) in the module; filled, q < 0.05 (1,000 permutations of the rewired labels within deciles of mean expression and degree; Benjamini–Hochberg across modules). ROSMAP and Mayo columns are separated by a gap. **c**, Percentage of DE genes among rewired genes (top 10%; coloured) and the percentage expected for genes of the same expression and degree (open); asterisk, q < 0.05 (permutation test as in **b**). Faded, Mayo regions, whose rewiring is not corrected for gene-level noise.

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

Se genera con la regla `plot_figureS2`, en `results/figures/figureS2/`. Junta los paneles que dejan `plot_network_metrics` (a–c: la curva J_ref y la robustez del índice de rewiring de la Figura 1) y `plot_figure2` (d y e: la robustez de la comparación entre rewiring y DE de la Figura 2c). Los paneles no llevan título: lo que muestra cada uno va en el pie de figura.

**a. Curva de J de referencia, J_ref(n).** Eje X: n (personas por red). Eje Y: J entre dos redes hechas con dos mitades del mismo grupo, sin ninguna persona en común. Un color por región y una forma por diagnóstico (círculo AD, triángulo CT); las 5 réplicas como puntos chicos y su promedio como punto grande. Grupos: DLPFC AD (n = 60, 100 y 140), DLPFC CT (70), HCN AD (85) y PCC AD (75). Líneas: el modelo J(A, B) = a_grupo + b · n, una recta por grupo con la misma pendiente; continua en los n medidos y punteada hasta el n donde se usa como J_ref (HCN 94, PCC 99). La pendiente sale de DLPFC AD, el único grupo con varios n. **Para qué sirve:** muestra que J sube con n aunque no haya ninguna diferencia biológica, que cada grupo tiene su propio nivel, y de dónde sale el denominador del índice de la Figura 1b.

**b. J directa AD vs CT en las 5 regiones**, sin dividir entre J_ref. Un punto por réplica, con el promedio y su desviación estándar; encima de TCX y CBE, la p de Wilcoxon de la predicción registrada. **Para qué sirve:** muestra los valores de J antes de normalizar; las regiones con más personas (DLPFC) tienen J más alta, que es lo que corrige el índice.

**c. Índice de rewiring con n = 90 en todas las redes** (análisis 2), solo en las 3 regiones de ROSMAP. Un punto por réplica, con el promedio y su desviación estándar en negro; línea punteada en 1. En cuántas de las 10 réplicas el orden de las regiones es el mismo que en la Figura 1b, y la τ de Kendall promedio, van en el pie de figura (la regla las escribe en su log). **Para qué sirve:** comprueba que el orden de las regiones no depende de que cada región tenga un n distinto. Con n = 90 casi no hay extrapolación de J_ref (DLPFC 0, HCN 5, PCC 15 personas).

**d. Otras definiciones de "recableado".** El OR de recableados × DE cuando "recableado" es el top 5%, 10% o 20%. Una línea por región; punto lleno si q < 0.05. **Para qué sirve:** comprueba que el resultado de la Figura 2c no depende del umbral de 10% elegido.

**e. Cada réplica AD por separado.** El OR de cada una de las 10 réplicas AD (puntos), calculado con el rewiring de esa réplica sola, junto al OR del promedio de las 10, que es la prueba principal (rombo). **Para qué sirve:** comprueba que el resultado no depende de qué donantes AD salieron en el sorteo.

> **Figure S2. Calibration of the reference similarity and robustness of the main results.**
> **a**, Reference similarity: J between two networks inferred from two disjoint halves of the same group, as a function of the number of samples per network (n). Colours, regions; circles, AD; triangle, CT; small dots, 5 replicates; large dots, mean. Lines, fitted model J = a_group + b·n (least squares, one level per group and a common slope b, estimated from DLPFC AD, the only group measured at several n); solid over the measured n, dotted up to the n at which the line gives J_ref(n) for the rewiring index. A logarithmic model, a + b·log(n), was rejected by a lack-of-fit test (P = 10⁻⁴). With the slope of the single-n groups 20% lower or higher, the rewiring index ranged from 0.82 to 0.86 (HCN) and from 0.82 to 0.91 (PCC). **b**, Edge Jaccard index between AD and CT networks (J, without normalization by J_ref) for each region, with AD and CT networks of equal size. Dots, AD subsamples (10 per region); black, mean ± s.d. The registered prediction (TCX more rewired than CBE) tested on J with a two-sided Wilcoxon rank-sum test (p shown). **c**, Rewiring index with AD and CT both subsampled to n = 90 donors in the three ROSMAP regions (10 subsamples per region). Dots, subsamples; black, mean ± s.d. The region order matched that of Fig. 1b in 8 of 10 subsamples (mean Kendall τ = 0.87). **d**, Odds ratio of rewired × DE genes when rewired genes are defined as the top 5%, 10% or 20% by adjusted rewiring. Filled points, q < 0.05 (Benjamini–Hochberg across regions within each threshold). **e**, Odds ratio computed from each AD subsample alone (dots; top 10%), and from the rewiring averaged over the 10 subsamples (diamonds; main analysis, Fig. 2c). Dashed lines, no rewiring (index = 1) or no association (odds ratio = 1).

## Tablas suplementarias

| # | Contenido | Archivo |
|---|---|---|
| T1 | Genes recableados robustos por región (top 10% en ≥ 8 de 10 réplicas), ordenados por rewiring ajustado: los genes con más rewiring | `rewiring_robust.tsv` |
| T2 | Módulos de CT por región: tamaño, término GO principal, cohesión en AD contra el azar y prueba de genes recableados; y todos los términos GO significativos de cada módulo | `modules/modules.tsv`, `modules/{región}_go.tsv` |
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
| Ningún módulo se desarma más que por azar (lo que salió) | El panel 2b se lee por los puntos: dónde se concentran los genes recableados. El mensaje es que AD cambia vecinos dentro de módulos que siguen existiendo |
| No hay enriquecimiento de genes de riesgo | Se reporta la tabla descriptiva (T4) y el bajo poder de la prueba |

## Decisiones pendientes

1. **Revista objetivo:** define el número de figuras, el tamaño de los paneles y cuánto va al suplemento.

## Decisiones tomadas

- **Enfoque:** biología primero, con el marco metodológico como apoyo.
- **Enriquecimiento funcional:** GO Biological Process de cada módulo de CT (`config/config.yaml`, `go`). Se quitó el GO de los genes "solo recableados" (antes 2b): casi no daba términos significativos.
- **Figura 2b sin redes nuevas:** la referencia de cohesión sale de las mitades AD de la curva de J_ref (`modules: reference`), no de mitades CT, que habrían pedido 60 redes nuevas. Mayo queda sin referencia.
- **Hubs (análisis 5):** sin panel en la Figura 2; se quedan en la tabla T3 y en el análisis de genes de riesgo.
- **Genes de riesgo:** solo los 55 genes de los 42 loci nuevos de Bellenguez et al. (2022); los 33 loci ya conocidos no se incluyen.
- **Red consenso:** se quitó del diseño, porque ningún análisis la usa.
- **Control de densidad (J con los top-k enlaces):** se quitó del diseño. Las redes que se comparan tienen el mismo n, y el grado medio de AD y CT se muestra en las Figuras 1e y 1f.
- **Validación con redes simuladas:** prueba interna, sin figura en el paper.
- **Esquema del estudio en la Figura 1:** sí, como panel 1a, hecho a mano (`docs/figures/figure1a.pdf`).
