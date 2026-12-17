# Cell type expression profiles

``` r

library(multideconv)
```

## **Expression profiles of the deconvolution features**

Deconvolution estimates how much of each cell type a sample contains.
[`compute_expression_profiles()`](https://verapancaldilab.github.io/multideconv/reference/compute_expression_profiles.md)
goes one step further and estimates which genes each cell type
expresses, from the bulk expression and the estimated proportions.

This article uses the deconvolution of the bulk RNA-seq of Mariathasan
et al. (`deconv_bulk`) and its cell type subgroups (see the [Cell type
subgroup
analysis](https://verapancaldilab.github.io/multideconv/articles/a3_subgroups.md)
article):

``` r

deconv_bulk = multideconv::deconv_bulk
deconv_subgroups = compute.deconvolution.analysis(deconvolution = deconv_bulk, corr = 0.7)
```

Bulk expression is modelled as a mixture of cell types: across samples,
the expression of a gene is the sum of the proportions times the
expression of the gene in each cell type. Within each method-signature
combination (e.g. all `CBSX_LM22_*` features), the function regresses
the bulk expression of each gene on the proportions with non-negative
least squares, which gives the expression of the gene in each cell type.
The fit uses all the samples together, so there is **one profile per
cell type for the whole cohort**, not one per sample.

Inputs:

- **expression**: bulk expression, genes as rows and samples as columns,
  on a **linear scale** (e.g. TPM, not log-transformed).
- **deconvolution**: the raw deconvolution of the same samples (matched
  by sample name).
- **subgroups** (optional): the output of
  [`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md).
  Each subgroup gets the gene-wise median of the profiles of its
  members, as its abundance is the median of their estimates; features
  that joined no subgroup keep their own profile.

Each method-signature combination needs more samples than cell types
(e.g. more than 22 for LM22); otherwise the function warns that the
profiles are not unique. Here we use the 30 samples of `raw_counts`
(Mariathasan et al.), normalised to TPM:

``` r

tpm = ADImpute::NormalizeTPM(multideconv::raw_counts, log = FALSE)
deconv_tpm = deconv_bulk[colnames(tpm), ]

# One profile per raw method-signature feature
profiles = compute_expression_profiles(tpm, deconv_tpm)
#> Expression profiles: 30 samples, 12675 genes, 37 method-signature combinations
dim(profiles) # genes x features of deconv_tpm
#> [1] 12675   399

# One profile per feature of the subgrouped matrix
profiles_subgroups = compute_expression_profiles(tpm, deconv_tpm, subgroups = deconv_subgroups)
#> Expression profiles: 30 samples, 12675 genes, 37 method-signature combinations
dim(profiles_subgroups) # genes x features of deconv_subgroups[["Deconvolution matrix"]]
#> [1] 12675   191
```

The output is a matrix with genes as rows and deconvolution features as
columns, so
[`extract_cell_type()`](https://verapancaldilab.github.io/multideconv/reference/extract_cell_type.md)
selects the profiles of one cell type:

``` r

m2_profiles = extract_cell_type(profiles_subgroups, cell_type = "Macrophages.M2")
round(head(m2_profiles[, 1:4]), 1)
#>         Macrophages.M2_Subgroup.1 Macrophages.M2_Subgroup.2
#> A1BG                          0.0                       0.0
#> NAT2                          0.0                       0.0
#> ADA                         921.2                      68.2
#> CDH2                          0.0                       0.0
#> AKT3                        864.3                       0.0
#> GAGE12F                       0.0                       0.0
#>         Macrophages.M2_Subgroup.3 Macrophages.M2_Subgroup.4
#> A1BG                            0                       0.0
#> NAT2                            0                       0.0
#> ADA                             0                       0.0
#> CDH2                            0                       0.0
#> AKT3                            0                     447.5
#> GAGE12F                         0                       0.0
```

**NOTE:** the whole bulk expression is explained by the cell types of
each signature. For signatures without tumour or stromal cell types
(e.g. LM22), expression coming from those cells is assigned to the cell
types the signature has. Interpret the profiles of such signatures with
this in mind.

## **Pathway activities of the expression profiles**

An expression profile can be scored like any expression sample.
[`compute_profile_pathways()`](https://verapancaldilab.github.io/multideconv/reference/compute_profile_pathways.md)
estimates pathway activities in one or more profiles with the univariate
linear model (ULM) of [decoupleR](https://saezlab.github.io/decoupleR/)
([Badia-i-Mompel et al. 2022](#ref-badia2022decoupler)), by default with
the 14 PROGENy pathways ([Schubert et al.
2018](#ref-schubert2018progeny)). For each pathway, ULM regresses the
profile (log2(TPM + 1)) on the weights of the pathway’s responsive
genes; the score is the t-value of the slope (\> 0: the profile is
higher in the genes that go up with the pathway). P-values are adjusted
with Benjamini-Hochberg across the pathways of each profile.

Without `network`, the function downloads the human PROGENy network with
[`decoupleR::get_progeny()`](https://saezlab.github.io/decoupleR/reference/get_progeny.html)
(it needs the OmnipathR package and an internet connection). Here we
give it a local copy of the PROGENy network (500 responsive genes per
pathway with their weights), and score two M2 macrophage subgroups:

``` r

# remotes::install_github("saezlab/decoupleR") # if needed (no longer in Bioconductor)
progeny = read.csv("Results/Pathways_collection_PROGENy.csv", row.names = 1)

m2_pathways = compute_profile_pathways(m2_profiles,
                                       features = c("Macrophages.M2_Subgroup.2", "Macrophages.M2_Subgroup.3"),
                                       network = progeny)
```

![Bar plots of the PROGENy pathway ULM scores of the expression profiles
of two M2 macrophage
subgroups](a4_expression_profiles_files/figure-html/unnamed-chunk-5-1.png)

``` r

head(m2_pathways)
#>                     Feature  Pathway    Score      p_value        p_adj
#> 1 Macrophages.M2_Subgroup.2 JAK-STAT 6.266060 3.822924e-10 5.352094e-09
#> 2 Macrophages.M2_Subgroup.2     TGFb 3.295418 9.854540e-04 3.449089e-03
#> 3 Macrophages.M2_Subgroup.2     VEGF 2.738639 6.178027e-03 1.441540e-02
#> 4 Macrophages.M2_Subgroup.2 Androgen 2.518377 1.180193e-02 2.360386e-02
#> 5 Macrophages.M2_Subgroup.2     TNFa 2.245543 2.475048e-02 4.331334e-02
#> 6 Macrophages.M2_Subgroup.2     NFkB 1.605177 1.084798e-01 1.463106e-01
```

The output has one row per profile and pathway (`Score`, `p_value`,
`p_adj`); the plot shows one panel per profile, with the pathways in the
same order. Add `file_name` to save it in `Results/`.

Badia-i-Mompel, Pau, Jesús Vélez Santiago, Jana Braunger, et al. 2022.
“decoupleR: Ensemble of Computational Methods to Infer Biological
Activities from Omics Data.” *Bioinformatics Advances* 2 (1): vbac016.
<https://doi.org/10.1093/bioadv/vbac016>.

Schubert, Michael, Bertram Klinger, Martina Klünemann, et al. 2018.
“Perturbation-Response Genes Reveal Signaling Footprints in Cancer Gene
Expression.” *Nature Communications* 9 (1): 20.
<https://doi.org/10.1038/s41467-017-02391-6>.
