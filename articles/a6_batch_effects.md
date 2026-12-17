# Handling batch effects

``` r

library(multideconv)
```

## **Cell type subgroups across several cohorts**

When your samples come from multiple cohorts or batches, simple
Pearson/Spearman correlations can be confounded by cohort structure.
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
accepts a `batch` argument that switches the internal correlation to
**partial correlation**, controlling for cohort membership in the
correlations used to build the subgroups.

The `batch` vector must be a factor or character vector with one label
per sample, in the same order as the rows of the deconvolution matrix (a
numeric vector is used as a single linear covariate).

``` r

deconv_bulk = multideconv::deconv_bulk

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

## **Replicating the subgroups and machine learning**

Subgroups built with `batch` are used like any others:
[`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md)
computes them in a new cohort from its raw deconvolution (see the [Cell
type subgroup
analysis](https://verapancaldilab.github.io/multideconv/articles/a3_subgroups.md)
article). The batch only changes which features are grouped, not how the
subgroup scores are computed.

In machine learning with `pipeML` (see the [Machine learning
workflows](https://verapancaldilab.github.io/multideconv/articles/a7_machine_learning.md)
article), give the cohort of each training sample in the `batch_var`
argument of `pipeML::train_models()`:
`pipeML::prepare_multideconv_folds()` then passes the cohorts of the
training samples of each fold as `batch` to
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md),
and the folds are stratified by cohort.
