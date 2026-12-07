# Methods (draft): from data acquisition to Figure 1

Draft text for the manuscript. Values in square brackets are still to be filled in.

## Data

Residualized RNA-seq counts, covariates and differential expression results were obtained from the AMP-AD RNA-seq Harmonization Study (Synapse syn26720676; [access date]) for ROSMAP (Bennett et al., 2018): dorsolateral prefrontal cortex (DLPFC), posterior cingulate cortex (PCC) and head of the caudate nucleus (HCN, labelled "ACC" in the harmonized covariates; syn27034471), and for Mayo (Allen et al., 2016): temporal cortex (TCX) and cerebellum (CBE). Counts were residualized by the sageseqr pipeline for sex, age at death, post-mortem interval, RNA integrity number (RIN), sequencing metrics, batch and individual, keeping the effect of diagnosis within each region. All genes were used (18,859 in ROSMAP; 19,437 in Mayo). Alzheimer's disease (AD) and control (CT) diagnoses were taken from the harmonized metadata; other categories were excluded. For donors with two samples of the same region (n = 8), the sample with the highest RIN was kept. Final groups (AD/CT): DLPFC 289/141, HCN 171/94, PCC 150/99, TCX 80/68 and CBE 79/65.

## Network inference

Networks were inferred with ARACNe-AP (Lachmann et al., 2016) using every gene as a candidate regulator, a mutual information threshold at P = 10⁻⁸ and 100 bootstraps consolidated at P < 0.05. Edges were treated as undirected and unweighted. All networks used the same parameters and genes.

## Subsampling designs for the rewiring analyses

To measure rewiring between AD and CT without confounding by sample size or sex, each network was inferred from a subsample of donors drawn under one of three designs. The two networks of each comparison had the same number of donors (n) and the same proportion of women, drawn separately by sex at the proportion of the CT group (if one sex ran short, the other filled the gap). All draws used fixed seeds.

1. **Matched n (main).** In each region, one network from all CT donors was compared with ten networks from random AD subsamples of the same size (n = 141, 94, 99, 68 and 65 for DLPFC, HCN, PCC, TCX and CBE).
2. **Common n.** In the ROSMAP regions, AD and CT were both subsampled to n = 90, ten times, and compared pairwise.
3. **Disjoint halves.** From one group (region and diagnosis), two subsamples of n donors with no donor in common were drawn, five times: DLPFC AD (n = 60, 100, 140), DLPFC CT (70), HCN AD (85) and PCC AD (75), the last three being the largest n each group allows.

## Network comparison

Networks were compared by the edge Jaccard index (J; shared edges / edges in either network); the Spearman correlation of gene degree; the normalized mutual information (NMI; Danon et al., 2005) of Leiden communities (Traag et al., 2019; modularity, resolution 1, fixed seed), both computed over genes with edges in both networks; and the mean degree (2 × edges / genes with edges).

## Reference similarity and rewiring index

Because J increases with n even without biological differences, J(AD, CT) was normalized by the J expected between two networks of the same group, J_ref(n), estimated from the disjoint halves (design 3). Halves were disjoint because AD and CT share no donors. J between halves was modelled as J = a_g + b·n, with one level per group and a common slope, by least squares. The slope was estimated from DLPFC AD, the only group measured at several n (b = 6.07 × 10⁻⁴ per donor); the linear model fitted these data (lack-of-fit P = 0.66), whereas a logarithmic model did not (P = 10⁻⁴). The other groups set their level from a single n. DLPFC CT was included only as a diagnostic of CT reproducibility.

J_ref(n) of each region was the line of its AD group at the n of its comparison, and the rewiring index was J(AD, CT) / J_ref(n): 1 indicates that AD and CT are as similar as two networks of the same group, and values below 1 indicate rewiring. For HCN and PCC this extrapolates the group's line by 9 and 24 donors, assuming a common slope; as a sensitivity analysis, J_ref was recomputed with the slope of single-n groups 20% lower and higher. The index was computed for ROSMAP only. Mayo groups were too small for halves of the required n, and the ROSMAP reference gave indices above 1 in Mayo; TCX and CBE, whose networks have almost the same n, were compared with the direct J.

Regions were ordered by mean index. The order was re-estimated in each common-n replicate (design 2), where extrapolation is smaller, and summarized by the number of replicates with the same order and the mean Kendall's τ.

## Comparison between TCX and CBE

Rewiring in TCX, affected early in AD (Braak and Braak, 1991), and CBE, relatively spared, was compared with a two-sided Wilcoxon rank-sum test on J(AD, CT) of the ten AD networks of each region. TCX networks have three more donors than CBE networks, which alone raises J by ~0.0018.

## Gene-level rewiring

For each gene, the change of neighbours was 1 − the Jaccard index of its neighbours in each AD network and in the CT network, averaged over the ten AD networks, for genes with at least five neighbours in AD (mean) or CT. The adjusted rewiring was the residual of a linear model within each region: change of neighbours ~ gene noise + log(mean degree) + mean expression (AveExpr). Gene noise was the change of neighbours between the disjoint halves of the region's AD group (DLPFC n = 140, HCN 85, PCC 75), averaged over the five pairs; Mayo regions were modelled without it. Robust rewired genes were those in the top 10% of adjusted rewiring in at least eight of the ten AD networks. Overlap between pairs of regions was tested with Fisher's exact test over genes analysed in both regions, with Benjamini–Hochberg correction across the ten pairs.

## Software

The workflow was implemented in Snakemake 9.26.1 with conda environments. ARACNe-AP (commit 30967ea) ran on OpenJDK 17; analyses used R 4.5.3 with igraph 2.3.4 and ggplot2 4.0.3. Code is available at [repository URL].

## References

- Allen M, Carrasquillo MM, Funk C, et al. (2016). Human whole genome genotype and transcriptome data for Alzheimer's and other neurodegenerative diseases. *Scientific Data* 3:160089.
- Bennett DA, Buchman AS, Boyle PA, et al. (2018). Religious Orders Study and Rush Memory and Aging Project. *Journal of Alzheimer's Disease* 64(s1):S161–S189.
- Braak H, Braak E (1991). Neuropathological stageing of Alzheimer-related changes. *Acta Neuropathologica* 82:239–259.
- Danon L, Díaz-Guilera A, Duch J, Arenas A (2005). Comparing community structure identification. *Journal of Statistical Mechanics* P09008.
- Lachmann A, Giorgi FM, Lopez G, Califano A (2016). ARACNe-AP: gene network reverse engineering through adaptive partitioning inference of mutual information. *Bioinformatics* 32:2233–2235.
- Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9:5233.
