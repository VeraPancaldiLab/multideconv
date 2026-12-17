# multideconv

[![R-CMD-check](https://github.com/VeraPancaldiLab/multideconv/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/VeraPancaldiLab/multideconv/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/VeraPancaldiLab/multideconv/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/VeraPancaldiLab/multideconv/actions/workflows/pkgdown.yaml)

An integrative pipeline for combining first and second generation cell
type deconvolution results

![](reference/figures/overview.png?raw=true)

*Figure 1. A schematic overview of the `multideconv` pipeline*

## Installation

`multideconv` requires R \>= 4.3.3. On R 4.3.0 to 4.3.2, first install a
newer version of the `Matrix` package (R 4.3.3 already includes it):

``` r

pak::pkg_install("Matrix@1.6-5")
```

To avoid GitHub API rate limit issues during installation, we recommend
setting up GitHub authentication by creating and storing a Personal
Access Token (PAT). You can do this with the following steps:

``` r

# install.packages(c("usethis", "gitcreds"))
usethis::create_github_token() #Create a Personal Access Token (if you don't have)
gitcreds::gitcreds_set() #Add the token
```

You can install the development version of `multideconv` from
[GitHub](https://github.com/) with:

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

Step-by-step articles are available on the [package
website](https://VeraPancaldiLab.github.io/multideconv/articles/multideconv.html):

1.  [Cell-type
    deconvolution](https://VeraPancaldiLab.github.io/multideconv/articles/a1_deconvolution.html):
    first-generation methods and the built-in signatures
    ([`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md)).
2.  [scRNA-seq
    deconvolution](https://VeraPancaldiLab.github.io/multideconv/articles/a2_single_cell.html):
    metacells and second-generation methods with a single-cell reference
    ([`create_metacells()`](https://verapancaldilab.github.io/multideconv/reference/create_metacells.md),
    `compute.deconvolution(sc_deconv = TRUE)`).
3.  [Cell type subgroup
    analysis](https://VeraPancaldiLab.github.io/multideconv/articles/a3_subgroups.html):
    cell type nomenclature, subgroups, extracting a cell type,
    aggregating cell types into groups and replicating the subgroups in
    a new cohort
    ([`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md),
    [`standardize_celltype_colnames()`](https://verapancaldilab.github.io/multideconv/reference/standardize_celltype_colnames.md),
    [`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md),
    [`extract_cell_type()`](https://verapancaldilab.github.io/multideconv/reference/extract_cell_type.md),
    [`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md),
    [`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md)).
4.  [Cell type expression
    profiles](https://VeraPancaldiLab.github.io/multideconv/articles/a4_expression_profiles.html):
    gene expression profile of each deconvolution feature and its
    pathway activities
    ([`compute_expression_profiles()`](https://verapancaldilab.github.io/multideconv/reference/compute_expression_profiles.md),
    [`compute_profile_pathways()`](https://verapancaldilab.github.io/multideconv/reference/compute_profile_pathways.md)).
5.  [Cell types
    signatures](https://VeraPancaldiLab.github.io/multideconv/articles/a5_signatures.html):
    pseudo-bulk profiles, new signatures from single-cell data and
    benchmarking
    ([`create_sc_pseudobulk()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_pseudobulk.md),
    [`create_sc_signatures()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_signatures.md),
    [`compute.benchmark()`](https://verapancaldilab.github.io/multideconv/reference/compute.benchmark.md)).
6.  [Handling batch
    effects](https://VeraPancaldiLab.github.io/multideconv/articles/a6_batch_effects.html):
    subgroups across several cohorts
    (`compute.deconvolution.analysis(batch = )`).
7.  [Machine learning
    workflows](https://VeraPancaldiLab.github.io/multideconv/articles/a7_machine_learning.html):
    leakage-free classification and survival models on the subgroups
    with [pipeML](https://github.com/VeraPancaldiLab/pipeML), whose
    `prepare_multideconv_folds()` learns the subgroups inside each
    cross-validation fold.

## General usage

These are basic examples which shows you how to use `multideconv` for
different tasks. For a detailed tutorial, see [Get
started](https://VeraPancaldiLab.github.io/multideconv/articles/multideconv.html)

Before running `multideconv`, make sure to set your working directory.
The `Results/` folder, where outputs will be saved, will be created in
this directory.

``` r

setwd('~/path/to/directory')
library(multideconv)
```

The function calculates cell abundance based on cell type signatures
using different methods and signatures through the function
`compute.deconvolution` which takes as input the bulk RNAseq gene
expression matrix either as raw or normalized counts.

``` r

deconv = compute.deconvolution(raw.counts, normalized = T, credentials.mail = "xxxx", credentials.token = "xxxxxx", file_name = "Tutorial") 
deconv = compute.deconvolution(raw.counts, normalized = T, credentials.mail = "xxxx", credentials.token = "xxxxxx", methods = c("Quantiseq", "CBSX", "DWLS"), file_name = "Test") 
deconv = compute.deconvolution(raw.counts, normalized = T, credentials.mail = "xxxx", credentials.token = "xxxxxx", signatures_select = c("BPRNACan", "LM22"), file_name = "Tutorial")
deconv = compute.deconvolution(raw.counts, normalized = T, credentials.mail = "xxxx", credentials.token = "xxxxxx", sc_deconv = T, sc_matrix = sc.object, cell_label = cell_labels, sample_label = bath_ids, name_sc_signature = "Signature_test", file_name = "Test")
```

**NOTE**: `CIBERSORTx` is included in the deconvolution methods, but
it’s not an open-source program. To run it, please ask for a token in
[CIBERSORTx](https://cibersortx.stanford.edu/register.php) and once
obtained, provided your username and password on the parameters
`credentials.mail` and `credentials.token`.

Also CIBERSORTx ask to have
[docker](https://kinsta.com/blog/install-docker-ubuntu/#installing-docker-desktop-on-ubuntu)
install in your computer. Once installed, be sure to concede permission
to manage docker as a non-root user. For verify this, go to the terminal
and run:

``` R
docker ps
```

If you don’t have any error, congrats you are go to go!

If you receive an error of permission, just run:

``` R
sudo groupadd docker
sudo usermod -aG docker ${USER}
```

Then restart your computer and try again

``` R
docker ps
```

Now, you should be able to run deconvolution using CIBERSORTx without
any problems :)

For processing the deconvolution features obtained from
`compute.deconvolution`, you can use the
`compute.deconvolution.analysis` function.

``` r

processed_deconvolution = compute.deconvolution.analysis(deconvolution, corr = 0.7, return = T)
```

Users can also run second-generation deconvolution methods using their
single cell data, by setting `sc_deconv = TRUE` in
[`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md).
`sc_matrix` is the single-cell count matrix (genes x cells),
`sc_metadata` its cell metadata, and `cell_label` / `sample_label` the
metadata columns with the cell type and the sample of each cell. Use
`methods = character(0)` to run only the single-cell methods.

``` r

deconv_sc = compute.deconvolution(raw_counts, normalized = TRUE, methods = character(0), sc_deconv = TRUE, sc_matrix = sc_object, sc_metadata = sc_metadata, methods_sc = c("BayesPrism", "MuSic", "SCDC"), cell_label = "cell_type", sample_label = "sample", name_sc_signature = "MyReference", workers = 4)
```

## Shiny app

`multideconv` includes an interactive Shiny app with five tabs:
**Welcome**, **Deconvolution**, **Analysis**, **Profiles & Pathways**
(expression profiles of the cell type features and their PROGENy pathway
activities) and **Benchmark**.

### For non-coding users (recommended)

A ready-to-use launcher script is included at the root of the
repository: **`launch_app.R`**.

**Option A — RStudio:**

1.  Open the `multideconv` folder and double-click `multideconv.Rproj`
    to open the project in RStudio.
2.  In the *Files* panel, click `launch_app.R` to open it.
3.  Click the **Source** button (top-right of the editor).
4.  The app opens automatically in your browser at
    `http://127.0.0.1:3838`.

**Option B — Terminal:**

``` bash
Rscript launch_app.R
```

To stop the app, press **Ctrl+C** in the console (or click the red
**Stop** button in RStudio).

> **Note:** the launcher allows uploads up to 2 GB and opens the browser
> automatically.

### For R users

``` r

devtools::load_all()
shiny::runApp("inst/shiny", host = "127.0.0.1", port = 3838, launch.browser = TRUE)
```

## Cell types nomenclature

`multideconv` works based on established cell naming conventions to
simplify analysis and processing. Thus, if you would like to use your
own deconvolution results or signatures, please make sure to follow
these formats. The table below lists all recognized cell type groups and
the standardized column name suffix each group is mapped to.

| Cell type group                      | Standardized name suffix       |
|--------------------------------------|--------------------------------|
| B cells                              | `B.cells`                      |
| B cells — naive                      | `B.naive.cells`                |
| B cells — memory                     | `B.memory.cells`               |
| Plasma cells                         | `Plasma`                       |
| CD4 T cells                          | `CD4.cells`                    |
| CD4 T cells — memory activated       | `CD4.memory.activated`         |
| CD4 T cells — memory resting         | `CD4.memory.resting`           |
| CD4 T cells — naive                  | `CD4.naive`                    |
| CD4 T cells — non-regulatory         | `CD4.non.regulatory`           |
| CD4 T cells — regulatory (Tregs)     | `CD4.regulatory`               |
| CD8 T cells                          | `CD8.cells`                    |
| T helper cells                       | `T.cells.helper`               |
| T gamma-delta cells                  | `T.cells.gamma.delta`          |
| T cells — proliferative              | `T.cells.proliferative`        |
| NK cells                             | `NK.cells`                     |
| NK cells — activated                 | `NK.activated`                 |
| NK cells — resting                   | `NK.resting`                   |
| NKT cells                            | `NKT.cells`                    |
| Myeloid cells (generic)              | `Myeloid.cells`                |
| Monocytes                            | `Monocytes`                    |
| Neutrophils                          | `Neutrophils`                  |
| Eosinophils                          | `Eosinophils`                  |
| Basophils                            | `Basophils`                    |
| Mast cells                           | `Mast.cells`                   |
| Mast cells — activated               | `Mast.activated.cells`         |
| Mast cells — resting                 | `Mast.resting.cells`           |
| Macrophages (generic)                | `Macrophages.cells`            |
| Macrophages M0                       | `Macrophages.M0`               |
| Macrophages M1                       | `Macrophages.M1`               |
| Macrophages M2                       | `Macrophages.M2`               |
| Dendritic cells (generic)            | `Dendritic.cells`              |
| Dendritic cells — activated          | `Dendritic.activated.cells`    |
| Dendritic cells — resting            | `Dendritic.resting.cells`      |
| Dendritic cells — plasmacytoid (pDC) | `Dendritic.plasmacytoid.cells` |
| Cancer / malignant cells             | `Cancer`                       |
| Epithelial cells                     | `Epithelial`                   |
| Endothelial cells                    | `Endothelial`                  |
| Fibroblasts                          | `Fibroblasts`                  |
| Cancer-associated fibroblasts (CAF)  | `CAF`                          |
| Pericytes                            | `Pericytes`                    |
| Mural cells                          | `Mural.cells`                  |
| Myocytes                             | `Myocytes`                     |

Each output column is prefixed by `<method>_<signature>_` followed by
the suffix above. Unrecognized cell types are kept as-is under the
`extra` group and will be discarded during
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
unless passed via `cells_extra`. The full list is also available in R
with
[`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md).

## How to add cell types other than the ones present in the nomenclature?

If you want `multideconv` to consider other cells, it is pretty simple!
Just use the argument cells_extra in the function
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md).

Let’s say you want to add mesenchymal and adipocytes cells:

``` r

processed_deconvolution = compute.deconvolution.analysis(deconvolution, corr = 0.7, cells_extra = c("mesenchymal", "adipocytes")) 
```

And that’s it, just make sure the name you are putting in cells_extra is
exactly the name of your cells in your deconvolution matrix!

## How to aggregate cell types into groups?

Signatures do not describe cell types with the same level of detail
(e.g. `Macrophages.M1`, `Macrophages.M2` and `Monocytes` in one
signature, `Myeloid.cells` in another). To compare them at the same
level, you can optionally run
[`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md)
on the output of
[`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md):

``` r

groups = list(Myeloid.cells = c("Macrophages.cells", "Macrophages.M0", "Macrophages.M1", "Macrophages.M2", "Monocytes", "Dendritic.cells"),
              Lymphocytes = c("B.cells", "CD4.cells", "CD8.cells", "NK.cells"))
deconvolution_groups = aggregate_cell_groups(deconvolution, cell_groups = groups)
```

For every method-signature combination with at least two cell types of
the group, a new feature `<method>_<signature>_<group>` with their sum
is added, and the function prints which cell types were summed in each
combination. The original features are kept, and combinations that
already estimate the group are left as they are.

The result is a deconvolution matrix as any other, but remember two
things when you use it afterwards:

- In
  [`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md),
  [`compute.benchmark()`](https://verapancaldilab.github.io/multideconv/reference/compute.benchmark.md)
  and `pipeML::prepare_multideconv_folds()`, pass the group names that
  are not in the nomenclature (here `Lymphocytes`) via `cells_extra`,
  otherwise these groups are discarded.
- Before
  [`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md),
  aggregate the same groups in the new cohort, otherwise their features
  are set to `NA`.

## How to add other signatures?

You can include other signatures into the analysis by adding them as
.txt into the folder `Results/custom_signatures`. Please make sure that
your signature name is not splitted by “\_” or any other character, use
single-word names.

## How does my single cell data is used for deconvolution?

`multideconv` includes second generation methods that allows users to
input single cell data and use it for constructing signatures
‘on-the-fly’ and deconvolve the bulk RNAseq data.

Because most of the times scRNAseq data can be big and sparse matrices,
we applied ‘preprocessing’ steps to avoid crashing the computer. For
this, `multideconv` construct metacells per cell type and patient from
the single cell data using the KNN algorithm. This is done essentially
by executing different tasks per cluster in parallel for N workers and
once finished, it computes deconvolution using the reduced single cell
object.

**NOTE**: If you encounter missing packages for certain deconvolution
methods (e.g., `MuSiC`, `SCDC`) during the pipeline, make sure to
install the versions maintained by the `omnideconv` team. These versions
are patched to work seamlessly with `omnideconv` functions:

``` r

devtools::install_github("omnideconv/MuSiC")
devtools::install_github("omnideconv/SCDC")
```

## Issues

If you encounter any problems or have questions about the package, we
encourage you to open an issue
[here](https://github.com/VeraPancaldiLab/multideconv/issues). We’ll do
our best to assist you!

## Authors

`multideconv` was developed by [Marcelo
Hurtado](https://github.com/mhurtado13) in supervision of [Vera
Pancaldi](https://github.com/VeraPancaldi) and is part of the
[Pancaldi](https://github.com/VeraPancaldiLab) team. Currently, Marcelo
is the primary maintainer of this package.

## Citing `multideconv`

If you use `multideconv` in a scientific publication, we would
appreciate citation to the :

*Hurtado, M., Essabbar, A., Khajavi, L., & Pancaldi, V. (2025).
multideconv – Integrative pipeline for cell type deconvolution from bulk
RNAseq using first and second generation methods. bioRxiv.
<https://doi.org/10.1101/2025.04.29.651220>*
