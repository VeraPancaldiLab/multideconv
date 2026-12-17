# multideconv

`multideconv` is an integrative pipeline for combining first- and
second-generation cell type deconvolution methods from bulk RNA-seq
data, as described in [Hurtado et al.,
2025](https://www.biorxiv.org/content/10.1101/2025.04.29.651220v2.article-info).

## Installation

`multideconv` requires R \>= 4.3.3. On R 4.3.0 to 4.3.2, first install a
newer version of the `Matrix` package (R 4.3.3 already includes it):

``` r

pak::pkg_install("Matrix@1.6-5")
```

To avoid GitHub API rate limit issues, set up a Personal Access Token
(PAT) before installing:

``` r

# install.packages(c("usethis", "gitcreds"))
usethis::create_github_token()
gitcreds::gitcreds_set()
```

Install `multideconv` from GitHub:

``` r

# install.packages("pak")
pak::pkg_install("VeraPancaldiLab/multideconv")
```

Two of the default methods of
[`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md),
DeconRNASeq and DWLS, are optional dependencies and are not installed
automatically. Install them with:

``` r

pak::pkg_install(c("bioc/DeconRNASeq", "omnideconv/DWLS"))
```

DeconRNASeq was removed from Bioconductor (release 3.22), so it is
installed from Bioconductor’s GitHub mirror.

## Tutorials

Step-by-step tutorials are available in the **Articles** section of the
navigation bar:

1.  **[Cell-type
    deconvolution](https://verapancaldilab.github.io/multideconv/articles/a1_deconvolution.md)**
    — run first-generation deconvolution methods and access the built-in
    signatures
    ([`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md))
2.  **[scRNA-seq
    deconvolution](https://verapancaldilab.github.io/multideconv/articles/a2_single_cell.md)**
    — build metacells and run second-generation methods with a
    single-cell reference
    ([`create_metacells()`](https://verapancaldilab.github.io/multideconv/reference/create_metacells.md),
    `compute.deconvolution(sc_deconv = TRUE)`)
3.  **[Cell type subgroup
    analysis](https://verapancaldilab.github.io/multideconv/articles/a3_subgroups.md)**
    — cell type nomenclature, cell type subgroups, extracting a cell
    type, aggregating cell types into groups and replicating the
    subgroups in a new cohort
    ([`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md),
    [`standardize_celltype_colnames()`](https://verapancaldilab.github.io/multideconv/reference/standardize_celltype_colnames.md),
    [`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md),
    [`extract_cell_type()`](https://verapancaldilab.github.io/multideconv/reference/extract_cell_type.md),
    [`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md),
    [`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md))
4.  **[Cell type expression
    profiles](https://verapancaldilab.github.io/multideconv/articles/a4_expression_profiles.md)**
    — gene expression profile of each deconvolution feature and its
    pathway activities
    ([`compute_expression_profiles()`](https://verapancaldilab.github.io/multideconv/reference/compute_expression_profiles.md),
    [`compute_profile_pathways()`](https://verapancaldilab.github.io/multideconv/reference/compute_profile_pathways.md))
5.  **[Cell types
    signatures](https://verapancaldilab.github.io/multideconv/articles/a5_signatures.md)**
    — pseudo-bulk profiles, new signatures from single-cell data and
    benchmarking against known proportions
    ([`create_sc_pseudobulk()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_pseudobulk.md),
    [`create_sc_signatures()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_signatures.md),
    [`compute.benchmark()`](https://verapancaldilab.github.io/multideconv/reference/compute.benchmark.md))
6.  **[Handling batch
    effects](https://verapancaldilab.github.io/multideconv/articles/a6_batch_effects.md)**
    — cell type subgroups across several cohorts
    (`compute.deconvolution.analysis(batch = )`)
7.  **[Machine learning
    workflows](https://verapancaldilab.github.io/multideconv/articles/a7_machine_learning.md)**
    — leakage-free classification and survival models on the subgroups
    with `pipeML` (`pipeML::prepare_multideconv_folds()`)

## Citation

If you use `multideconv` in a scientific publication, please cite:

> Hurtado, M., Essabbar, A., Khajavi, L., & Pancaldi, V. (2025).
> *multideconv – Integrative pipeline for cell type deconvolution from
> bulk RNAseq using first and second generation methods.* bioRxiv.
> <https://doi.org/10.1101/2025.04.29.651220>
