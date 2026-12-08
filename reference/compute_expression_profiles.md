# Estimate the expression profile of each deconvolution feature

Estimates, for every gene, its expression in each cell type of the
deconvolution, from the bulk expression and the estimated proportions.
It works on the raw deconvolution (one profile per method-signature
feature) and on the subgroups (one profile per feature of the subgrouped
matrix).

## Usage

``` r
compute_expression_profiles(
  expression,
  deconvolution,
  subgroups = NULL,
  cells_extra = NULL,
  verbose = TRUE
)
```

## Arguments

- expression:

  Bulk expression matrix with genes as rows and samples as columns, on a
  linear scale (e.g. TPM).

- deconvolution:

  The raw deconvolution matrix of the same samples (samples as rows,
  `<method>_<signature>_<cell type>` features as columns, e.g. the
  output of
  [`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md)).
  With `subgroups`, it must be the matrix the subgroups were built from
  (or contain all their member features). Samples are matched by name
  with the columns of `expression`.

- subgroups:

  Optional output of
  [`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md).
  If given, one profile is returned per feature of its "Deconvolution
  matrix" (subgroups and features that joined no subgroup); otherwise
  one per feature of `deconvolution`.

- cells_extra:

  Character vector of cell type names that are not in the nomenclature
  (e.g. custom signature cell types), used to recognise the
  method-signature combination of each feature.

- verbose:

  Boolean value to whether print the number of samples, genes and
  method-signature combinations used.

## Value

A matrix with the genes as rows and the deconvolution features as
columns (the features of `deconvolution`, or of the subgroups
"Deconvolution matrix" when `subgroups` is given), with the estimated
expression of each gene in each feature, on the scale of `expression`.

## Details

Bulk expression is modelled as a mixture of the cell types: across
samples, the expression of a gene is the sum of the cell type
proportions times the expression of the gene in each cell type. The
proportions of one method-signature combination (e.g. all `CBSX_LM22_*`
features) describe the same samples, so each combination is fitted on
its own: for each gene, non-negative least squares
([`nnls::nnls()`](https://rdrr.io/pkg/nnls/man/nnls.html)) of its bulk
expression on the proportions of the combination gives its expression in
each of the combination's cell types. The fit uses all the samples
together, so there is one profile per cell type for the whole cohort
(not one per sample).

With `subgroups`, each subgroup gets the gene-wise median of the
profiles of its members (as subgroup abundances are the median of their
members), and each feature that joined no subgroup keeps its own
profile.

Notes:

- `expression` must be on a linear scale (e.g. TPM), not
  log-transformed: the mixture is linear.

- Each method-signature combination needs more samples than cell types
  (e.g. more than 22 for LM22); otherwise the fit has no unique solution
  and a warning is given.

- The whole bulk expression is explained by the cell types of each
  combination. For signatures without tumour or stromal cell types,
  expression coming from those cells is assigned to the cell types the
  signature has.

## Examples

``` r
# \donttest{
data("raw_counts")
data("deconv_bulk")

tpm = ADImpute::NormalizeTPM(raw_counts, log = FALSE)
#> Converting input to matrix.
deconv = deconv_bulk[colnames(tpm), ]

# One profile per raw method-signature feature
profiles = compute_expression_profiles(tpm, deconv)
#> Expression profiles: 30 samples, 12675 genes, 37 method-signature combinations

# One profile per subgroup (and per feature that joined no subgroup)
subgroups = compute.deconvolution.analysis(deconv, corr = 0.7)
profiles_subgroups = compute_expression_profiles(tpm, deconv, subgroups = subgroups)
#> Expression profiles: 30 samples, 12675 genes, 37 method-signature combinations
# }
```
