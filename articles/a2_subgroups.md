# Cell type subgroup analysis

``` r

library(multideconv)
```

## **Cell type nomenclature**

Every deconvolution feature is named `<method>_<signature>_<cell type>`,
where the cell type comes from a fixed vocabulary. The subgroup
analysis,
[`extract_cell_type()`](https://verapancaldilab.github.io/multideconv/reference/extract_cell_type.md),
[`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md)
and
[`compute.benchmark()`](https://verapancaldilab.github.io/multideconv/reference/compute.benchmark.md)
all rely on it to know which features estimate the same cell type.
[`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md)
returns this vocabulary; names given in `cells_extra` are appended at
its end:

``` r

get_cell_type_nomenclature()
#>  [1] "B.cells"                      "B.naive.cells"               
#>  [3] "B.memory.cells"               "Macrophages.cells"           
#>  [5] "Macrophages.M0"               "Macrophages.M1"              
#>  [7] "Macrophages.M2"               "Monocytes"                   
#>  [9] "Neutrophils"                  "NK.cells"                    
#> [11] "NK.activated"                 "NK.resting"                  
#> [13] "NKT.cells"                    "CD4.cells"                   
#> [15] "CD4.memory.activated"         "CD4.memory.resting"          
#> [17] "CD4.naive"                    "CD8.cells"                   
#> [19] "CD4.regulatory"               "CD4.non.regulatory"          
#> [21] "T.cells.helper"               "T.cells.gamma.delta"         
#> [23] "Dendritic.cells"              "Dendritic.activated.cells"   
#> [25] "Dendritic.resting.cells"      "Cancer"                      
#> [27] "Endothelial"                  "Eosinophils"                 
#> [29] "Plasma"                       "Myocytes"                    
#> [31] "Fibroblasts"                  "Mast.cells"                  
#> [33] "Mast.activated.cells"         "Mast.resting.cells"          
#> [35] "CAF"                          "Dendritic.plasmacytoid.cells"
#> [37] "Myeloid.cells"                "Basophils"                   
#> [39] "Epithelial"                   "Pericytes"                   
#> [41] "Mural.cells"                  "T.cells.proliferative"       
#> [43] "uncharacterized_cell"
tail(get_cell_type_nomenclature(cells_extra = "Lymphocytes"), 3)
#> [1] "T.cells.proliferative" "uncharacterized_cell"  "Lymphocytes"
```

[`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md)
already names its output with this nomenclature. Deconvolution results
computed outside multideconv (other tools or your own signatures) often
use other names for the same cell types.
[`standardize_celltype_colnames()`](https://verapancaldilab.github.io/multideconv/reference/standardize_celltype_colnames.md)
renames the cell type (the part after the last `_`) to the multideconv
nomenclature, so those results can be analysed together with the
multideconv ones:

``` r

set.seed(123)
custom = matrix(runif(15), nrow = 3,
                dimnames = list(paste0("Sample", 1:3),
                                c("MyMethod_MySignature_B cells", "MyMethod_MySignature_T cells CD8",
                                  "MyMethod_MySignature_Tregs", "MyMethod_MySignature_Monocyte",
                                  "MyMethod_MySignature_Unknown")))
colnames(standardize_celltype_colnames(custom))
#> [1] "MyMethod_MySignature_B.cells"        "MyMethod_MySignature_Monocytes"     
#> [3] "MyMethod_MySignature_Unknown"        "MyMethod_MySignature_CD8.cells"     
#> [5] "MyMethod_MySignature_CD4.regulatory"
```

Cell types that are not recognised (here `Unknown`) keep their name:
list them in `cells_extra`, otherwise they are discarded by
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md).

## **Cell type processing**

Deconvolution analysis reduces the dimensionality and heterogeneity of
the deconvolution results. It uses the cell type processing algorithm
described in the paper [Hurtado et al.,
2025](https://www.biorxiv.org/content/10.1101/2025.04.29.651220v2.article-info).
It returns the cell type subgroups composition and the reduced
deconvolution matrix, saved in the `Results/` directory.

Within each cell type, features (method-signature estimates) are grouped
by complete-linkage hierarchical clustering of their correlations:
features form a subgroup only if **every pair** of them correlates at
least `corr` (non-significant correlations count as 0). Each subgroup is
summarised by the median of its members.

Key parameters:

- **deconvolution**: Matrix of raw deconvolution results (output of
  [`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md))
- **corr**: Minimum correlation threshold to group features
- **return**: Whether to return results and save output files to the
  `Results/` directory
- **batch**: Optional factor vector of cohort/batch labels (see section
  below on batch correction)

``` r

deconv_bulk = multideconv::deconv_bulk
deconv_subgroups = compute.deconvolution.analysis(deconvolution = deconv_bulk,
                                                  corr = 0.7,
                                                  file_name = "Tutorial",
                                                  return = TRUE)
```

The result is a named list with six elements:

``` r

names(deconv_subgroups)
#> [1] "Deconvolution matrix"                        
#> [2] "Deconvolution subgroups per cell types"      
#> [3] "Deconvolution subgroups composition"         
#> [4] "Discarded features with high number of zeros"
#> [5] "Discarded features with low variance"        
#> [6] "Discarded cell types"
```

Access the reduced deconvolution matrix (samples × subgroups):

``` r

head(deconv_subgroups[["Deconvolution matrix"]][, sample(ncol(deconv_subgroups[["Deconvolution matrix"]]), 5)])
#>                 DeconRNASeq_LM22_NK.resting CAF_Subgroup.2
#> SAM7f0d9cc7f001                 0.000000000      0.6441841
#> SAM4305ab968b90                 0.067962353      0.8101822
#> SAMcf018fee2acd                 0.000000000      0.6036892
#> SAMcc4675f394a1                 0.026058312      0.8201997
#> SAM49f9b2e57aa5                 0.004815376      0.6674839
#> SAM2e7aa8fa0ab3                 0.027179316      0.8455423
#>                 Mast.activated.cells_Subgroup.1 Epidish_LM22_NK.resting
#> SAM7f0d9cc7f001                      0.02267745             0.028704844
#> SAM4305ab968b90                      0.00000000             0.004255925
#> SAMcf018fee2acd                      0.00000000             0.000000000
#> SAMcc4675f394a1                      0.00000000             0.028160832
#> SAM49f9b2e57aa5                      0.00000000             0.037073355
#> SAM2e7aa8fa0ab3                      0.02263764             0.000000000
#>                 CBSX_CBSX.NSCLC.PBMCs.scRNAseq_CD8.cells
#> SAM7f0d9cc7f001                                0.0000000
#> SAM4305ab968b90                                0.0000000
#> SAMcf018fee2acd                                0.0000000
#> SAMcc4675f394a1                                0.2018982
#> SAM49f9b2e57aa5                                0.1279815
#> SAM2e7aa8fa0ab3                                0.3302735
```

Inspect subgroup composition (which methods/signatures were merged into
each subgroup):

``` r

deconv_subgroups[["Deconvolution subgroups composition"]]$B.cells
#> $B.cells_Subgroup.1
#> [1] "CBSX_BPRNACan_B.cells"            "CBSX_BPRNACan3DProMet_B.cells"   
#> [3] "CBSX_BPRNACanProMet_B.cells"      "DWLS_BPRNACan_B.cells"           
#> [5] "DWLS_BPRNACan3DProMet_B.cells"    "DWLS_BPRNACanProMet_B.cells"     
#> [7] "Epidish_BPRNACan_B.cells"         "Epidish_BPRNACan3DProMet_B.cells"
#> [9] "Epidish_BPRNACanProMet_B.cells"  
#> 
#> $B.cells_Subgroup.2
#> [1] "CBSX_CBSX.HNSCC.scRNAseq_B.cells"       
#> [2] "DeconRNASeq_CBSX.HNSCC.scRNAseq_B.cells"
#> [3] "DWLS_CBSX.HNSCC.scRNAseq_B.cells"       
#> [4] "Epidish_CBSX.HNSCC.scRNAseq_B.cells"    
#> 
#> $B.cells_Subgroup.3
#> [1] "CBSX_CBSX.Melanoma.scRNAseq_B.cells"   
#> [2] "DWLS_CBSX.Melanoma.scRNAseq_B.cells"   
#> [3] "Epidish_CBSX.Melanoma.scRNAseq_B.cells"
#> 
#> $B.cells_Subgroup.4
#> [1] "DeconRNASeq_BPRNACan_B.cells"        
#> [2] "DeconRNASeq_BPRNACan3DProMet_B.cells"
#> [3] "DeconRNASeq_BPRNACanProMet_B.cells"  
#> 
#> $B.cells_Subgroup.5
#> [1] "DeconRNASeq_CCLE.TIL10_B.cells" "DeconRNASeq_TIL10_B.cells"     
#> 
#> $B.cells_Subgroup.6
#> [1] "DWLS_CBSX.NSCLC.PBMCs.scRNAseq_B.cells"   
#> [2] "Epidish_CBSX.NSCLC.PBMCs.scRNAseq_B.cells"
deconv_subgroups[["Deconvolution subgroups composition"]]$Macrophages.M2
#> $Macrophages.M2_Subgroup.1
#> [1] "CBSX_BPRNACan_Macrophages.M2"           
#> [2] "CBSX_BPRNACanProMet_Macrophages.M2"     
#> [3] "DWLS_BPRNACan_Macrophages.M2"           
#> [4] "DWLS_BPRNACan3DProMet_Macrophages.M2"   
#> [5] "DWLS_BPRNACanProMet_Macrophages.M2"     
#> [6] "Epidish_BPRNACan_Macrophages.M2"        
#> [7] "Epidish_BPRNACan3DProMet_Macrophages.M2"
#> [8] "Epidish_BPRNACanProMet_Macrophages.M2"  
#> 
#> $Macrophages.M2_Subgroup.2
#> [1] "CBSX_LM22_Macrophages.M2"    "DWLS_LM22_Macrophages.M2"   
#> [3] "Epidish_LM22_Macrophages.M2"
#> 
#> $Macrophages.M2_Subgroup.3
#> [1] "DeconRNASeq_BPRNACan_Macrophages.M2"        
#> [2] "DeconRNASeq_BPRNACan3DProMet_Macrophages.M2"
#> [3] "DeconRNASeq_BPRNACanProMet_Macrophages.M2"  
#> 
#> $Macrophages.M2_Subgroup.4
#> [1] "DeconRNASeq_CCLE.TIL10_Macrophages.M2"
#> [2] "DeconRNASeq_TIL10_Macrophages.M2"     
#> 
#> $Macrophages.M2_Subgroup.5
#> [1] "DWLS_CCLE.TIL10_Macrophages.M2"    "Epidish_CCLE.TIL10_Macrophages.M2"
#> 
#> $Macrophages.M2_Subgroup.6
#> [1] "DWLS_TIL10_Macrophages.M2"    "Epidish_TIL10_Macrophages.M2"
deconv_subgroups[["Deconvolution subgroups composition"]]$Dendritic.cells
#> $Dendritic.cells_Subgroup.1
#> [1] "CBSX_CBSX.HNSCC.scRNAseq_Dendritic.cells"   
#> [2] "DWLS_CBSX.HNSCC.scRNAseq_Dendritic.cells"   
#> [3] "Epidish_CBSX.HNSCC.scRNAseq_Dendritic.cells"
```

If your deconvolution matrix contains non-standard cell types (see
README), specify them using `cells_extra` to ensure proper subgrouping.
If not specified, they will be discarded automatically.

``` r

deconv_subgroups = compute.deconvolution.analysis(deconvolution = deconv_pseudo,
                                                  corr = 0.7,
                                                  return = TRUE,
                                                  cells_extra = c("Mesenchymal", "Lymphocytes"),
                                                  file_name = "Tutorial")
```

## **Extracting the features of a cell type**

To look at one cell type,
[`extract_cell_type()`](https://verapancaldilab.github.io/multideconv/reference/extract_cell_type.md)
returns only its features, using the multideconv nomenclature
([`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md)).
It works on the raw deconvolution (features
`<method>_<signature>_<cell type>`) and on the subgrouped one (subgroups
`<cell type>_Subgroup.<i>`, plus the features of that cell type that did
not join any subgroup). The cell type is matched exactly: `"B.cells"`
does not return `B.naive.cells` or `B.memory.cells`.

On the raw deconvolution, it returns every method-signature estimate of
the cell type:

``` r

m2_raw = extract_cell_type(deconv_bulk, cell_type = "Macrophages.M2")
dim(m2_raw)
#> [1] 192  25
head(colnames(m2_raw))
#> [1] "CBSX_BPRNACan_Macrophages.M2"        
#> [2] "CBSX_BPRNACan3DProMet_Macrophages.M2"
#> [3] "CBSX_BPRNACanProMet_Macrophages.M2"  
#> [4] "CBSX_CCLE.TIL10_Macrophages.M2"      
#> [5] "CBSX_LM22_Macrophages.M2"            
#> [6] "CBSX_TIL10_Macrophages.M2"
```

On the output of
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
(or its “Deconvolution matrix”), it returns the subgroups first, then
the features that remained alone. With `plot = TRUE`, it draws one bar
per feature with its mean across samples (± standard error); add
`file_name` to save the plot in `Results/`:

``` r

m2_subgroups = extract_cell_type(deconv_subgroups, cell_type = "Macrophages.M2", plot = TRUE)
```

![Bar plot of the mean estimate of each M2 macrophage feature across
samples](a2_subgroups_files/figure-html/unnamed-chunk-10-1.png)

``` r

colnames(m2_subgroups)
#>  [1] "Macrophages.M2_Subgroup.1"           
#>  [2] "Macrophages.M2_Subgroup.2"           
#>  [3] "Macrophages.M2_Subgroup.3"           
#>  [4] "Macrophages.M2_Subgroup.4"           
#>  [5] "Macrophages.M2_Subgroup.5"           
#>  [6] "Macrophages.M2_Subgroup.6"           
#>  [7] "CBSX_BPRNACan3DProMet_Macrophages.M2"
#>  [8] "CBSX_CCLE.TIL10_Macrophages.M2"      
#>  [9] "CBSX_TIL10_Macrophages.M2"           
#> [10] "DeconRNASeq_LM22_Macrophages.M2"     
#> [11] "Quantiseq_Macrophages.M2"
```

The output is a data frame with the same samples (rows) as the input, so
it can be used directly in other analyses. Cell types that are not in
the nomenclature (custom signatures, or groups made with
[`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md))
are given in `cells_extra`, as in
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md).

## **Expression profiles of the deconvolution features**

Deconvolution estimates how much of each cell type a sample contains.
[`compute_expression_profiles()`](https://verapancaldilab.github.io/multideconv/reference/compute_expression_profiles.md)
goes one step further and estimates which genes each cell type
expresses, from the bulk expression and the estimated proportions.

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

### Pathway activities of the expression profiles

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
subgroups](a2_subgroups_files/figure-html/unnamed-chunk-13-1.png)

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

**NOTE:**
[`compute_profile_pathways()`](https://verapancaldilab.github.io/multideconv/reference/compute_profile_pathways.md)
replaces
[`compute.subgroup.pathways()`](https://verapancaldilab.github.io/multideconv/reference/compute.subgroup.pathways.md),
which is deprecated: instead of correlating the abundance of each
subgroup across samples with bulk pathway activities, it scores the
expression profile of the subgroup itself.

## **Aggregating cell types into groups**

Signatures do not describe cell types with the same level of detail: one
reports `Macrophages.M1`, `Macrophages.M2` and `Monocytes`, another one
only `Myeloid.cells`. To compare them at the same level, or to match a
coarser ground truth (e.g. H&E or flow cytometry), you can sum cell
types into groups with
[`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md).
It is an optional step after
[`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md),
independent of the subgroup analysis: it takes a deconvolution matrix
and returns it with the group features added.

`cell_groups` is a named list: each name is a group and each element
contains the cell types to sum, written as in
[`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md).
For every method-signature combination, the function adds a new feature
`<method>_<signature>_<group>`:

- Cell types are summed only **within the same method-signature
  combination**, where the estimates are proportions of the same sample.
- The original features are kept.
- A combination that already estimates the group (e.g. a signature with
  its own `Myeloid.cells`) is left as it is.
- A combination needs at least `min_types = 2` cell types of the group,
  otherwise it is skipped (the group would be a copy of a single cell
  type).

The function prints which cell types were summed in each combination:

``` r

myeloid = list(Myeloid.cells = c("Macrophages.cells", "Macrophages.M0", "Macrophages.M1", "Macrophages.M2",
                                 "Monocytes", "Dendritic.cells", "Dendritic.activated.cells",
                                 "Dendritic.resting.cells"))

deconv_groups = aggregate_cell_groups(deconv_bulk, cell_groups = myeloid)
#> 
#> Group 'Myeloid.cells'
#>   Quantiseq: Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.cells
#>   DeconRNASeq_BPRNACan: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   Epidish_BPRNACan: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   DeconRNASeq_BPRNACan3DProMet: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   Epidish_BPRNACan3DProMet: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   DeconRNASeq_BPRNACanProMet: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   Epidish_BPRNACanProMet: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   DeconRNASeq_CBSX.HNSCC.scRNAseq: Macrophages.cells + Dendritic.cells
#>   Epidish_CBSX.HNSCC.scRNAseq: Macrophages.cells + Dendritic.cells
#>   DeconRNASeq_CBSX.Melanoma.scRNAseq: skipped (1 member: Macrophages.cells)
#>   Epidish_CBSX.Melanoma.scRNAseq: skipped (1 member: Macrophages.cells)
#>   DeconRNASeq_CBSX.NSCLC.PBMCs.scRNAseq: skipped (1 member: Monocytes)
#>   Epidish_CBSX.NSCLC.PBMCs.scRNAseq: skipped (1 member: Monocytes)
#>   DeconRNASeq_CCLE.TIL10: Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.cells
#>   Epidish_CCLE.TIL10: Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.cells
#>   DeconRNASeq_TIL10: Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.cells
#>   Epidish_TIL10: Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.cells
#>   DWLS_BPRNACan: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   DWLS_BPRNACan3DProMet: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   DWLS_BPRNACanProMet: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   DWLS_CBSX.HNSCC.scRNAseq: Macrophages.cells + Dendritic.cells
#>   DWLS_CBSX.Melanoma.scRNAseq: skipped (1 member: Macrophages.cells)
#>   DWLS_CBSX.NSCLC.PBMCs.scRNAseq: skipped (1 member: Monocytes)
#>   DWLS_CCLE.TIL10: Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.cells
#>   DWLS_TIL10: Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.cells
#>   CBSX_BPRNACan: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   CBSX_BPRNACan3DProMet: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   CBSX_BPRNACanProMet: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes
#>   CBSX_CBSX.HNSCC.scRNAseq: Macrophages.cells + Dendritic.cells
#>   CBSX_CBSX.Melanoma.scRNAseq: skipped (1 member: Macrophages.cells)
#>   CBSX_CBSX.NSCLC.PBMCs.scRNAseq: skipped (1 member: Monocytes)
#>   CBSX_CCLE.TIL10: Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.cells
#>   CBSX_TIL10: Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.cells
#>   DeconRNASeq_LM22: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.activated.cells + Dendritic.resting.cells
#>   Epidish_LM22: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.activated.cells + Dendritic.resting.cells
#>   DWLS_LM22: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.activated.cells + Dendritic.resting.cells
#>   CBSX_LM22: Macrophages.M0 + Macrophages.M1 + Macrophages.M2 + Monocytes + Dendritic.activated.cells + Dendritic.resting.cells
#> 
#> To use the aggregated matrix in other functions:
#>   - replicate_deconvolution_subgroups(): aggregate the same groups in the new cohort first, otherwise their features are set to NA
```

A group name can be a cell type of the nomenclature (`Myeloid.cells`) or
a new name (`Lymphocytes`); new names must not contain `_` nor the name
of an existing cell type.

The returned matrix is a deconvolution matrix as any other, so it can be
given to
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
if you want the groups to be analysed too. They are then treated as one
more cell type.

**IMPORTANT:** group names that are not in the nomenclature (here
`Lymphocytes`) must be listed in `cells_extra`, otherwise these groups
are **discarded** by
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
(and by
[`compute.benchmark()`](https://verapancaldilab.github.io/multideconv/reference/compute.benchmark.md)
and
[`prepare_multideconv_folds()`](https://verapancaldilab.github.io/multideconv/reference/prepare_multideconv_folds.md)).
If in doubt, list all your group names: the ones already in the
nomenclature are simply ignored.
[`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md)
prints this reminder after the summed cell types.

``` r

groups = list(Myeloid.cells = myeloid$Myeloid.cells,
              Lymphocytes = c("B.cells", "B.naive.cells", "B.memory.cells", "Plasma",
                              "CD4.cells", "CD4.memory.activated", "CD4.memory.resting", "CD4.naive",
                              "CD4.regulatory", "CD4.non.regulatory", "CD8.cells",
                              "NK.cells", "NK.activated", "NK.resting"))

deconv_groups = aggregate_cell_groups(deconv_bulk, cell_groups = groups, verbose = FALSE)

deconv_subgroups_groups = compute.deconvolution.analysis(deconvolution = deconv_groups,
                                                         corr = 0.7,
                                                         cells_extra = "Lymphocytes")

deconv_subgroups_groups[["Deconvolution subgroups composition"]]$Myeloid.cells
#> $Myeloid.cells_Subgroup.1
#> [1] "CBSX_BPRNACan_Myeloid.cells"           
#> [2] "CBSX_BPRNACan3DProMet_Myeloid.cells"   
#> [3] "CBSX_BPRNACanProMet_Myeloid.cells"     
#> [4] "Epidish_BPRNACan_Myeloid.cells"        
#> [5] "Epidish_BPRNACan3DProMet_Myeloid.cells"
#> [6] "Epidish_BPRNACanProMet_Myeloid.cells"  
#> 
#> $Myeloid.cells_Subgroup.2
#> [1] "CBSX_CBSX.HNSCC.scRNAseq_Myeloid.cells"   
#> [2] "DWLS_CBSX.HNSCC.scRNAseq_Myeloid.cells"   
#> [3] "Epidish_CBSX.HNSCC.scRNAseq_Myeloid.cells"
#> 
#> $Myeloid.cells_Subgroup.3
#> [1] "CBSX_CCLE.TIL10_Myeloid.cells"    "DWLS_CCLE.TIL10_Myeloid.cells"   
#> [3] "Epidish_CCLE.TIL10_Myeloid.cells"
#> 
#> $Myeloid.cells_Subgroup.4
#> [1] "CBSX_LM22_Myeloid.cells"        "DeconRNASeq_LM22_Myeloid.cells"
#> [3] "DWLS_LM22_Myeloid.cells"        "Epidish_LM22_Myeloid.cells"    
#> 
#> $Myeloid.cells_Subgroup.5
#> [1] "DeconRNASeq_CCLE.TIL10_Myeloid.cells"
#> [2] "DeconRNASeq_TIL10_Myeloid.cells"     
#> 
#> $Myeloid.cells_Subgroup.6
#> [1] "DWLS_BPRNACan_Myeloid.cells"         "DWLS_BPRNACan3DProMet_Myeloid.cells"
#> [3] "DWLS_BPRNACanProMet_Myeloid.cells"  
#> 
#> $Myeloid.cells_Subgroup.7
#> [1] "DWLS_TIL10_Myeloid.cells"    "Epidish_TIL10_Myeloid.cells"
```

**IMPORTANT:** if you later replicate these subgroups in a new cohort
with
[`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md)
(see below), run
[`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md)
with the same `cell_groups` on the new deconvolution matrix first.
Otherwise the group features do not exist in the new cohort and are
returned as `NA` (with a warning).

``` r

deconv_new_groups = aggregate_cell_groups(deconv_new, cell_groups = groups)
deconv_new_subgroups = replicate_deconvolution_subgroups(deconv_subgroups_groups, deconv_new_groups)
```

**NOTE:** A group can list cell types of different levels of detail,
because each signature reports its own. Check the printed lines: within
one method-signature combination the summed cell types must not overlap
(a cell type together with its own subtypes would be counted twice).

## **Handling batch effects (multiple cohorts)**

When your samples come from multiple cohorts or batches, simple
Pearson/Spearman correlations can be confounded by cohort structure.
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
accepts a `batch` argument that switches the internal correlation to
**partial correlation**, controlling for cohort membership in the
correlations used to build the subgroups.

The `batch` vector must be a factor or character vector with one label
per sample, in the same order as the rows of the deconvolution matrix.

``` r

# Example: 'cohort' has one label per sample ("CohortA" / "CohortB"), in the same order as rownames(deconv_bulk)
cohort <- c(rep("CohortA", 96), rep("CohortB", 96))

deconv_subgroups_batch = compute.deconvolution.analysis(
  deconvolution = deconv_bulk,
  corr          = 0.7,
  batch         = cohort,
  file_name     = "Tutorial_batch",
  return        = TRUE
)
```

When `batch` is supplied:

- Correlations between features are **partial correlations** that remove
  the batch effect (via
  [`ppcor::pcor.test()`](https://rdrr.io/pkg/ppcor/man/pcor.test.html),
  with one indicator per batch).
- Subgroups are built from these partial correlations, so inter-cohort
  differences do not inflate feature similarity.

This approach is recommended whenever samples originate from distinct
studies, sequencing runs, or processing pipelines, as it prevents
cohort-specific signals from being mistaken for biologically meaningful
co-variation.

## **Replicate deconvolution subgroups in an independent set**

Cell subgroup identification through deconvolution is cohort-specific,
as it relies on correlation patterns across samples. This means that
subgroup definitions may vary across different splits or datasets. If
you aim to replicate the same subgroups identified in one dataset onto
another (e.g., for model validation), you can use the following
function.

The function below reconstructs and applies the subgroup signatures
derived from a previous deconvolution, making it especially useful when
transferring learned patterns across datasets — such as when training
and evaluating machine learning models.

``` r

deconv_1 = deconv_bulk[1:100,]
deconv_2 = deconv_bulk[101:192,]

deconv_subgroups = compute.deconvolution.analysis(deconvolution = deconv_1,
                                                  corr = 0.7,
                                                  file_name = "Tutorial",
                                                  return = FALSE)
deconv_subgroups_replicate = replicate_deconvolution_subgroups(deconv_subgroups,
                                                               deconv_2)
```

Badia-i-Mompel, Pau, Jesús Vélez Santiago, Jana Braunger, et al. 2022.
“decoupleR: Ensemble of Computational Methods to Infer Biological
Activities from Omics Data.” *Bioinformatics Advances* 2 (1): vbac016.
<https://doi.org/10.1093/bioadv/vbac016>.

Schubert, Michael, Bertram Klinger, Martina Klünemann, et al. 2018.
“Perturbation-Response Genes Reveal Signaling Footprints in Cancer Gene
Expression.” *Nature Communications* 9 (1): 20.
<https://doi.org/10.1038/s41467-017-02391-6>.
