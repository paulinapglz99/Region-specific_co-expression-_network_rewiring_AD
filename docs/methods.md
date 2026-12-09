# Methods (draft)

Draft text for the manuscript. Values in square brackets are still to be filled in.

## Data

Residualized RNA-seq counts, covariates and differential expression results were obtained from the AMP-AD RNA-seq Harmonization Study (Synapse syn26720676; [access date]) for ROSMAP (Bennett et al., 2018): dorsolateral prefrontal cortex (DLPFC), posterior cingulate cortex (PCC) and head of the caudate nucleus (HCN, labelled "ACC" in the harmonized covariates; syn27034471), and for Mayo (Allen et al., 2016): temporal cortex (TCX) and cerebellum (CBE). Counts were residualized by the sageseqr pipeline for sex, age at death, post-mortem interval, RNA integrity number (RIN), sequencing metrics, batch and individual, keeping the effect of diagnosis within each region. All genes were used (18,859 in ROSMAP; 19,437 in Mayo). Alzheimer's disease (AD) and control (CT) diagnoses were taken from the harmonized metadata; other categories were excluded. For donors with two samples of the same region (n = 8), the sample with the highest RIN was kept. Final groups (AD/CT): DLPFC 289/141, HCN 171/94, PCC 150/99, TCX 80/68 and CBE 79/65.

## Demographics

For each region and diagnosis, we summarized sex, age at death (below 80, 80–89 and 90 or more years; ages above 89 are censored as 90+ in the harmonized metadata), number of APOE ε4 alleles, RIN and post-mortem interval (PMI). AD and CT were compared within each region with Fisher's exact test for sex, age group and APOE ε4 alleles, and with the Wilcoxon rank-sum test for RIN and PMI.

## Network inference

Networks were inferred with ARACNe-AP (Lachmann et al., 2016) using every gene as a candidate regulator, a mutual information threshold at P = 10⁻⁸ and 100 bootstraps consolidated at P < 0.05. Edges were treated as undirected and unweighted. All networks used the same parameters and genes.

## Subsampling designs for the rewiring analyses

The similarity between two co-expression networks depends on the number of donors per network (n). With more donors, ARACNe-AP detects more edges, and two networks inferred from different donors are never identical, even without any biological difference between them. Each network was therefore inferred from a subsample of donors drawn under one of three designs:
- design 1 compares AD with CT;
- design 2 measures the similarity expected without biological differences;
- design 3 tests whether the order of regions depends on n.

In every draw, women and men were sampled separately to reach a fixed proportion of women. If one sex ran short, all its donors were taken and the other sex filled the remaining places, so that every network had the planned n. Each table of subsamples used its own fixed seed.

1. **Matched n (main comparison).** In each region, all CT donors were used, giving one CT network; CT was the smaller group in all five regions. AD donors were subsampled to the size of the CT group, with the proportion of women of CT, ten times, giving ten AD networks per region (n = 141, 94, 99, 68 and 65 for DLPFC, HCN, PCC, TCX and CBE). Each AD network was compared with the CT network of its region. The spread of the ten comparisons reflects which AD donors were drawn.
2. **Disjoint halves (reference similarity).** To measure how similar two networks are when they differ only in their donors, two subsamples of n donors with no donor in common (halves A and B) were drawn from a single group (one region and diagnosis), five times, keeping the proportion of women of that group.
   - **Why disjoint halves:** AD and CT networks share no donors. Bootstrap resamples, which share most donors, would overestimate the similarity.
   - **Which n each group allows:** two halves of n donors require 2n donors.
     - DLPFC AD (289 donors) was the only group large enough to be measured at several n: 60, 100 and 140.
     - HCN AD (171 donors) and PCC AD (150) were measured at the largest n their size allows, 85 and 75. These are below the n of their matched comparisons (94 and 99).
     - DLPFC CT was measured at n = 70, to compare the reproducibility of CT and AD networks.
     - The Mayo groups (65–80 donors) allow halves of only about 40 donors and were not used.
3. **Common n (robustness).** In the three ROSMAP regions, AD and CT were both subsampled to n = 90, with the proportion of women of CT, ten times. The AD and CT networks of each replicate were compared. With n = 90, just below the smallest group (HCN CT, 94 donors), all regions share one n. The reference similarity of design 2 is also extrapolated less: by 0, 5 and 15 donors in DLPFC, HCN and PCC, instead of 1, 9 and 24 in design 1.

Designs 1, 2 and 3 produced 55, 60 and 60 networks (175 in total).

## Network comparison

Networks were compared by the edge Jaccard index (J; shared edges / edges in either network); the Spearman correlation of gene degree; the normalized mutual information (NMI; Danon et al., 2005) of Leiden communities (Traag et al., 2019; modularity, resolution 1, fixed seed), both computed over genes with edges in both networks; and the mean degree (2 × edges / genes with edges).

## Reference similarity and rewiring index

J(AD, CT) cannot be interpreted alone. Even two networks from the same group have J below 1, and J increases with n. Each J(AD, CT) was therefore divided by J_ref(n), the J expected between two networks of n donors from the same group. J_ref(n) was estimated from the disjoint halves (design 2) in four steps.

1. **J between halves.** For each group and n, J(A, B) was computed for each of the five pairs of halves.
2. **Increase of J with n.** J between halves was modelled by least squares as J = a_g + b·n, with one level a_g per group and a slope b common to all groups.
   - **Where b comes from:** DLPFC AD is the only group measured at several n, so b is estimated from it. Mean J rose linearly from 0.032 at n = 60 to 0.081 at n = 140, giving b = 6.07 × 10⁻⁴ per donor.
   - **Why a straight line:** the linear model fitted these data (lack-of-fit P = 0.66), whereas a logarithmic model, a + b·log n, did not (P = 10⁻⁴).
   - **Groups measured at a single n:** their line passes through their mean J at that n.
3. **J_ref at the n of each comparison.** J_ref(n) of each region was the line of its AD group evaluated at the n of the comparison.
   - **Groups measured at a single n₀:** this equals J̄(n₀) + b·(n − n₀), the mean J between halves plus the increase expected for the donors by which the compared networks exceed the halves.
   - **Example, HCN:** J̄(85) = 0.046, so J_ref(94) = 0.046 + 6.07 × 10⁻⁴ × 9 = 0.051.
   - **Design 3:** the same lines gave J_ref(90).
4. **Rewiring index.** For each AD network, the rewiring index was J(AD, CT) / J_ref(n), and it was averaged over the ten AD networks of each region. An index of 1 indicates that AD and CT are as similar as two networks of the same group (no rewiring); values below 1 indicate rewiring.

**The common slope is an assumption** for HCN and PCC, whose lines were extrapolated by 9 and 24 donors. As a sensitivity analysis, J_ref was recomputed with their slope 20% lower and higher. DLPFC CT halves entered the model but were not used as a reference.

**The index was computed for ROSMAP only.** The Mayo groups were too small for halves of the required n, and the ROSMAP reference gave indices above 1 in Mayo. TCX and CBE, whose networks have almost the same n (68 and 65), were compared with the direct J.

**Region order.** Regions were ordered by mean index. The order was re-estimated in each common-n replicate (design 3) and summarized by the number of replicates with the same order as in design 1 and by the mean Kendall's τ.

## Comparison between TCX and CBE

Mayo has no reference similarity: two disjoint halves of the n of its comparisons would need 136 (TCX) and 130 (CBE) donors per group, but its groups have 65–80, and the ROSMAP reference could not be transferred to another cohort (it gave indices above 1). Rewiring in TCX and CBE was therefore compared with the direct J(AD, CT) (lower J, more rewiring). The direct J is comparable between the two regions because their networks have almost the same n (68 and 65); the three additional donors of TCX alone raise J by ~0.0018. The ten AD networks of each region were compared with a two-sided Wilcoxon rank-sum test.

## Gene-level rewiring

**Change of neighbours.** For each gene, its neighbours in an AD network were compared with its neighbours in the CT network of the same region. The change of neighbours was 1 − the Jaccard index of the two sets: 0 if the gene keeps the same neighbours, and 1 if it keeps none of them. It was computed for each of the ten AD networks and averaged. Genes with fewer than five neighbours in both AD (mean of the ten networks) and CT were excluded, because a change computed from a few neighbours is unstable.

**Adjusted rewiring.** Not all of the change of neighbours is due to AD. A gene also changes neighbours between two networks of the same group, and its change depends on its degree and expression. Gene noise was the change of neighbours of each gene between the two disjoint halves of the region's AD group (design 2; DLPFC n = 140, HCN 85, PCC 75), averaged over the five pairs. Within each region, the change of neighbours was regressed on gene noise, log mean degree (average of AD and CT) and mean expression (AveExpr). The residual was the adjusted rewiring: how much more a gene changes neighbours between AD and CT than its noise, degree and expression predict. Mayo regions have no halves, so their model had no noise term.

**Rewired genes.** In each region, rewired genes were the top 10% by adjusted rewiring. To check that they did not depend on which AD donors were drawn, the same model was fitted on each AD network alone. Robust rewired genes were in the top 10% in at least eight of the ten AD networks.

**Overlap between regions.** Whether two regions rewire the same genes was tested with Fisher's exact test on the robust rewired genes, over the genes analysed in both regions. P values were corrected with the Benjamini–Hochberg method across the ten pairs of regions. Genes robustly rewired in at least three of the five regions formed the shared core.

## Rewired genes and differential expression

**Differential expression.** We used the differential expression results of the AMP-AD RNA-seq Harmonization Study: one AD vs CT comparison per region, computed with all samples of the region. A gene was differentially expressed (DE) if its adjusted P was below 0.05 and its fold change was above 1.2 in either direction (|log2 fold change| > 0.263), the thresholds of the original analysis.

**Overlap test.** Whether rewired genes are more often DE than expected was tested by permutation. Expression and degree affect both how much a gene rewires and how likely it is to be DE, so genes were compared only with genes of similar expression and degree. Genes were grouped into strata by deciles of mean expression (AveExpr) crossed with deciles of mean degree. The DE labels were shuffled 1,000 times among genes of the same stratum, and each time we counted the rewired genes that were DE.
- **Expected number:** the mean of these counts.
- **P value:** two-sided, from the position of the observed count among the permuted counts.
- **Effect size:** the odds ratio of the 2 × 2 table of rewired × DE genes.

The test used the genes tested for rewiring in each region, and P values were corrected with the Benjamini–Hochberg method across regions. The same test, with the labels shuffled within the same strata, was used for the modules and transcription factors below.

**Robustness.** The test was repeated with rewired genes defined as the top 5% and top 20%, and with the adjusted rewiring of each AD network alone.

## Gene modules of the control networks

**Modules.** In each region, modules were the Leiden communities of the CT network (same settings as for the NMI) with at least 50 genes.

**Functional label.** Each module was tested for over-representation of Gene Ontology Biological Process terms with clusterProfiler (Wu et al., 2021).
- **Terms tested:** terms with 10 to 500 genes.
- **Universe:** the genes of the CT network.
- **Correction:** Benjamini–Hochberg within each module.

Each module was labelled with its most significant term.

**Cohesion in AD.** The cohesion of a module in a network was the fraction of the edges touching its genes that had both ends in the module.
- **Transfer:** a module is always most cohesive in the network where it was found, so we measured its transfer: its cohesion in another network divided by its cohesion in the network where it was found.
- **Observed transfer:** from the CT network to each of the ten AD networks, averaged on the log scale.
- **Reference modules:** to know how much transfer to expect without biological differences, modules were also found in one disjoint half of the region's AD group and transferred to the other half (both directions, five pairs; design 2).
- **Expected transfer:** small modules transfer worse, so a line log(transfer) ~ log(size) was fitted to the reference modules. The expected transfer of each CT module was read from this line at the size of the module.
- **Relative cohesion:** exp(observed − expected). A value of 1 means that the module holds together in AD as well as between two networks of the same group; values below 1 mean that it comes apart in AD.
- **P value:** two-sided, from the position of the module's residual among the residuals of the reference modules.

Mayo modules have no reference.

**Rewired genes in modules.** Whether rewired genes concentrate in a module was tested with the overlap test, over the genes tested for rewiring, with the rewired labels shuffled within strata of expression and degree. P values of cohesion and of rewired genes were corrected separately with the Benjamini–Hochberg method across all modules of all regions.

## Neighbours of an example gene

SLC5A3, robustly rewired in four regions, was used to show what rewiring means for a single gene. In each region, its neighbours were classified from the CT network and the ten AD networks:
- **Kept:** a neighbour in CT and in at least eight AD networks.
- **Lost:** a neighbour in CT and in at most two AD networks.
- **Gained:** not a neighbour in CT, and a neighbour in at least eight AD networks.

Neighbours in between were left unclassified. Each neighbour was assigned to its module in the CT network of the region.

## Transcription factors

**Transcription factors among rewired genes.** We used the 1,639 human transcription factors (TFs) of Lambert et al. (2018). Over-representation of TFs among rewired and robust rewired genes was tested with the overlap test (rewired labels shuffled within strata of expression and degree; Benjamini–Hochberg across regions).

**Regulon activity.** The regulon of a TF was its set of neighbours in the CT network of the region.
- **Mode of regulation:** the Spearman correlation between the TF and each target in the CT samples.
- **Weight of each target:** the mutual information of the edge divided by the largest mutual information of the TF.
- **TFs tested:** those with at least 25 targets.

The change of activity of each TF in AD was estimated with msVIPER (Alvarez et al., 2016).
- **Signature:** a t test of AD vs CT for each gene, over all samples of the region, converted to a signed z score.
- **Null model:** the same signature with the sample labels shuffled 1,000 times.
- **Correction:** Benjamini–Hochberg within each region.

A positive normalized enrichment score (NES) means that the targets change in AD as if the TF were more active.

**Activity and disease severity.** The VIPER activity of each TF was computed in every sample, on the expression scaled to the CT samples (z scores from the CT mean and standard deviation). Within AD donors, activity was correlated (Spearman) with disease severity: MMSE at the last visit and Braak stage in ROSMAP, and Braak stage in Mayo. P values were corrected with the Benjamini–Hochberg method within each region and variable.

## Software

The workflow was implemented in Snakemake 9.26.1 with conda environments. ARACNe-AP (commit 30967ea) ran on OpenJDK 17; analyses used R 4.5.3 with igraph 2.3.4, clusterProfiler 4.18.4 (with org.Hs.eg.db 3.22.0), viper 1.44.0 and ggplot2 4.0.3. Code is available at [repository URL].

## References

- Alvarez MJ, Shen Y, Giorgi FM, et al. (2016). Functional characterization of somatic mutations in cancer using network-based inference of protein activity. *Nature Genetics* 48:838–847.
- Allen M, Carrasquillo MM, Funk C, et al. (2016). Human whole genome genotype and transcriptome data for Alzheimer's and other neurodegenerative diseases. *Scientific Data* 3:160089.
- Bennett DA, Buchman AS, Boyle PA, et al. (2018). Religious Orders Study and Rush Memory and Aging Project. *Journal of Alzheimer's Disease* 64(s1):S161–S189.
- Braak H, Braak E (1991). Neuropathological stageing of Alzheimer-related changes. *Acta Neuropathologica* 82:239–259.
- Danon L, Díaz-Guilera A, Duch J, Arenas A (2005). Comparing community structure identification. *Journal of Statistical Mechanics* P09008.
- Lambert SA, Jolma A, Campitelli LF, et al. (2018). The human transcription factors. *Cell* 172:650–665.
- Lachmann A, Giorgi FM, Lopez G, Califano A (2016). ARACNe-AP: gene network reverse engineering through adaptive partitioning inference of mutual information. *Bioinformatics* 32:2233–2235.
- Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9:5233.
- Wu T, Hu E, Xu S, et al. (2021). clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation* 2:100141.
