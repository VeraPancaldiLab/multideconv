# multideconv (development version)

## Breaking changes

- `prepare_multideconv_folds()` was removed: fold-aware construction of the deconvolution subgroups is now part of pipeML (`pipeML::prepare_multideconv_folds()`, given to `custom_features` of `pipeML::train_models()`), which gives the same folds, final model and test features. pipeML also computes the subgroups of new samples in `pipeML::compute_prediction()`.
- `compute.subgroup.pathways()` was removed: use `compute_expression_profiles()` and `compute_profile_pathways()`, which score the expression profile of each subgroup instead of correlating its abundance with bulk pathway activities. The Shiny app uses them too. `WGCNA` is no longer a suggested package.

## Documentation

- The articles were reorganised: Cell-type deconvolution, scRNA-seq deconvolution, Cell type subgroup analysis, Cell type expression profiles (new), Cell types signatures, Handling batch effects (new) and Machine learning workflows (rewritten for the current pipeML API, with ROC/precision-recall, Kaplan-Meier, time-dependent AUC and SHAP plots on the IMvigor210 cohort).

## New features

- New `compute_profile_pathways()`: scores pathway activities (decoupleR ULM; PROGENy by default) in expression profiles such as those of `compute_expression_profiles()`, with Benjamini-Hochberg adjusted p-values within each profile and a bar plot (one panel per profile). decoupleR is in Suggests.
- New `compute_expression_profiles()`: estimates the expression profile (genes x features) of each deconvolution feature from the bulk expression and the estimated proportions, by non-negative least squares within each method-signature combination (one profile per cell type for the whole cohort). With the output of `compute.deconvolution.analysis()`, each subgroup gets the gene-wise median of its members' profiles. Needs the `nnls` package (Suggests).
- New `extract_cell_type()`: returns the features of one cell type (multideconv nomenclature) from a raw or subgrouped deconvolution matrix, or from the output of `compute.deconvolution.analysis()`. The cell type is matched exactly (`B.cells` does not return `B.naive.cells`). With `plot = TRUE` it draws a bar plot with the mean of each feature across samples.
- New `aggregate_cell_groups()`: sums cell types into user-defined groups (e.g. Myeloid cells = macrophages + monocytes + dendritic cells) within each method-signature combination, adding a feature `<method>_<signature>_<group>`. The original features are kept, combinations that already estimate the group are left as they are and combinations with fewer than `min_types` (default 2) cell types of the group are skipped. It prints which cell types were summed in each combination.
- `aggregate_cell_groups()` is an optional step after `compute.deconvolution()`, independent of `compute.deconvolution.analysis()`. Its output is a deconvolution matrix as any other; group names that are not in the nomenclature (e.g. `Lymphocytes`) are given in `cells_extra` to `compute.deconvolution.analysis()` and `compute.benchmark()`.

# multideconv 0.2.0

## Breaking changes

- `compute.deconvolution.analysis()` now builds cell subgroups with complete-linkage hierarchical clustering of the feature correlations: features form a subgroup only if every pair of them correlates at least `corr`. Results no longer depend on the order of the columns.
- Subgroups are named `<CellType>_Subgroup.<i>`: the `.Iteration.<k>` suffix was removed.
- The pruning step was removed together with `removeCorrelatedFeatures()`: `compute.deconvolution.analysis()` and `prepare_multideconv_folds()` no longer have the `prune_thr` and `seed` arguments.
- The output of `compute.deconvolution.analysis()` no longer contains "Discarded groups with equal method" (same-method subgroups are kept) nor "High correlated deconvolution groups (>0.9) per cell type".
- The low-variance filter now removes features whose coefficient of variation (sd / mean) is below `cv_thr` (default 0.1) instead of the 25% least variable features: `var_quantile` was replaced by `cv_thr` in `compute.deconvolution.analysis()` and `prepare_multideconv_folds()`. Rare cell types are no longer removed only because their values are small.
- `computeCBSX()`, `computeDWLS()` and `computeMOMF()` are no longer exported. Second-generation methods are run with `compute.deconvolution(sc_deconv = TRUE)`.

## New features and improvements

- New cell types: `Dendritic.plasmacytoid.cells`, `Myeloid.cells`, `Basophils`, `Epithelial`, `Pericytes`, `Mural.cells` and `T.cells.proliferative`. `get_cell_type_nomenclature()` is the single source of the cell type vocabulary.
- A factor/character `batch` is adjusted with one indicator per batch, which is correct for 3 or more batches.
- `create_metacells()` works with Seurat 4 and Seurat 5 objects and with a default assay other than "RNA".
- `create_sc_pseudobulk()` now sums the counts of each sample's cells (previously the mean; identical after TPM normalisation), keeps sample names unchanged, saves a comma-separated CSV (previously tab-separated) and has a `return` argument to skip saving. `cells_labels` is no longer needed.
- `create_metacells()` metacells are now the **sum** of the counts of their cells (integer counts; previously the average), and `max_shared` defaults to 10 (previously 15, which with `k = 15` allowed metacells to overlap completely).
- CIBERSORTx is retried with fixed input/output folders when the container fails with error code 139.
- `compute.deconvolution()` skips CIBERSORTx with a warning when no credentials are given.
- `compute.subgroup.pathways()` returns the correlations and p-values per cell type (in addition to the PDFs), has a `corr_type` argument ("pearson" or "spearman"), uses `width`/`height` when given, keeps pathway and feature names unchanged and stops with a clear error when sample names do not match.
- `create_sc_signatures()` accepts method names in any case (and "CBSX" for "CIBERSORTx"), warns about unknown ones, replaces `_` in `name_signature` and reports overwritten signature files.
- `compute.benchmark()`: the scatter plots report one correlation per cell type instead of a single pooled correlation, and the heatmap labels show how many cell types each average is based on. For subgrouped input no "average" row is computed (a column such as `Subgroup.1` holds unrelated features).

## Bug fixes

- Bisque results were silently dropped from the second-generation deconvolution.
- Feature names with characters such as `-` are kept unchanged throughout the analysis and replication.
- `replicate_deconvolution_subgroups()`, `compute.benchmark()` and `prepare_multideconv_folds()` now handle edge cases (single ground-truth cell type, unnamed folds, stale fold files).

# multideconv 0.0.1

This is the first release version of multideconv! 🎉

- Added a `NEWS.md` file to track changes to the package.
- Main functions for cell type deconvolution:
    - `compute.deconvolution()`
    - `compute.deconvolution.analysis()`
    - `compute.deconvolution.preprocessing()`
    - `compute_methods_variable_signature()`
- Support for single-cell data for cell type deconvolution:
    - `create_metacells()`
    - `create_sc_pseudobulk()`
    - `create_sc_signatures()`
    - `compute_sc_deconvolution_methods()`
    - `compute.benchmark()`
- New vignettes:
    - [Getting started](https://verapancaldilab.github.io/multideconv/articles/multideconv.html)
