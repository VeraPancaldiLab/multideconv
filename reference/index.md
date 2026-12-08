# Package index

## Main

Public user-facing functions

- [`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md)
  : Compute deconvolution
- [`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
  : Compute cell type processing
- [`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md)
  : Aggregate cell types into groups
- [`extract_cell_type()`](https://verapancaldilab.github.io/multideconv/reference/extract_cell_type.md)
  : Extract the features of a cell type
- [`compute_expression_profiles()`](https://verapancaldilab.github.io/multideconv/reference/compute_expression_profiles.md)
  : Estimate the expression profile of each deconvolution feature
- [`compute_profile_pathways()`](https://verapancaldilab.github.io/multideconv/reference/compute_profile_pathways.md)
  : Pathway activities of expression profiles
- [`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md)
  : Replicate deconvolution subgroups in a new dataset
- [`prepare_multideconv_folds()`](https://verapancaldilab.github.io/multideconv/reference/prepare_multideconv_folds.md)
  : Prepare folds for multideconv cross-validation with processed
  training and test data

## Deprecated

Functions kept for backwards compatibility, to be removed in a future
version

- [`compute.subgroup.pathways()`](https://verapancaldilab.github.io/multideconv/reference/compute.subgroup.pathways.md)
  : Relate Deconvolution Subgroups to Pathway Activities (deprecated)

## Benchmarking

Public benchmarking workflow

- [`compute.benchmark()`](https://verapancaldilab.github.io/multideconv/reference/compute.benchmark.md)
  : Compute deconvolution benchmark

## Single cell functions

Public single-cell utilities

- [`create_metacells()`](https://verapancaldilab.github.io/multideconv/reference/create_metacells.md)
  : Create meta-cells from a single cell object using the KNN algorithm.
  This function is adapted from the R package hdWGCNA (Morabito et al.,
  2023)
- [`create_sc_pseudobulk()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_pseudobulk.md)
  : Create pseudo bulk from single cell object
- [`create_sc_signatures()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_signatures.md)
  : Create cell type signatures from scRNAseq

## Helpers

Exported helper functions for the cell type nomenclature

- [`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md)
  : Canonical cell type nomenclature used by multideconv
- [`standardize_celltype_colnames()`](https://verapancaldilab.github.io/multideconv/reference/standardize_celltype_colnames.md)
  : Standardize Cell Type Column Names

## Internal

Internal use (not exported functions)

- [`compute.deconvolution.preprocessing()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.preprocessing.md)
  : Compute deconvolution preprocessing
- [`compute_methods_variable_signature()`](https://verapancaldilab.github.io/multideconv/reference/compute_methods_variable_signature.md)
  : Compute deconvolution methods with variable signatures
- [`compute_sc_deconvolution_methods()`](https://verapancaldilab.github.io/multideconv/reference/compute_sc_deconvolution_methods.md)
  : Compute second-generation deconvolution methods
- [`computeCBSX()`](https://verapancaldilab.github.io/multideconv/reference/computeCBSX.md)
  : Computes CIBERSORTx (CBSX) using one signature
- [`computeCBSX_parallel()`](https://verapancaldilab.github.io/multideconv/reference/computeCBSX_parallel.md)
  : Compute CIBERSORTx (CBSX) in parallel across multiple signatures
- [`computeDWLS()`](https://verapancaldilab.github.io/multideconv/reference/computeDWLS.md)
  : Computes DWLS
- [`computeDWLS_parallel()`](https://verapancaldilab.github.io/multideconv/reference/computeDWLS_parallel.md)
  : Compute DWLS in parallel across multiple signatures
- [`computeDeconRNASeq()`](https://verapancaldilab.github.io/multideconv/reference/computeDeconRNASeq.md)
  : Computes DeconRNASeq
- [`computeEpiDISH()`](https://verapancaldilab.github.io/multideconv/reference/computeEpiDISH.md)
  : Computes EpiDISH
- [`computeMOMF()`](https://verapancaldilab.github.io/multideconv/reference/computeMOMF.md)
  : Computes MOMF
- [`computeMOMF_parallel()`](https://verapancaldilab.github.io/multideconv/reference/computeMOMF_parallel.md)
  : Compute MOMF in parallel across multiple signatures
- [`computeQuantiseq()`](https://verapancaldilab.github.io/multideconv/reference/computeQuantiseq.md)
  : Computes QuanTIseq
- [`compute_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/compute_subgroups.md)
  : Compute deconvolution subgroups
- [`compute.cell.types()`](https://verapancaldilab.github.io/multideconv/reference/compute.cell.types.md)
  : Cell types split from deconvolution
- [`corr_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/corr_subgroups.md)
  : Perform pairwise correlation across all features
- [`remove_low_variance()`](https://verapancaldilab.github.io/multideconv/reference/remove_low_variance.md)
  : Remove low variance deconvolution features
- [`process_group()`](https://verapancaldilab.github.io/multideconv/reference/process_group.md)
  : Build metacells for one cell type and sample group
- [`stratified_sample_cells()`](https://verapancaldilab.github.io/multideconv/reference/stratified_sample_cells.md)
  : Subsample cells per cell type
- [`unregister_dopar()`](https://verapancaldilab.github.io/multideconv/reference/unregister_dopar.md)
  : Reset the foreach backend to sequential
- [`ensure_results_dir()`](https://verapancaldilab.github.io/multideconv/reference/ensure_results_dir.md)
  : Create the Results output directory

## Package Data

Example data

- [`raw_counts`](https://verapancaldilab.github.io/multideconv/reference/raw_counts.md)
  : Raw counts
- [`deconv_bulk`](https://verapancaldilab.github.io/multideconv/reference/deconv_bulk.md)
  : Bulk deconvolution matrix
- [`deconvolution`](https://verapancaldilab.github.io/multideconv/reference/deconvolution.md)
  : Deconvolution matrix
- [`metacells_data`](https://verapancaldilab.github.io/multideconv/reference/metacells_data.md)
  : Metacells data
- [`metacells_metadata`](https://verapancaldilab.github.io/multideconv/reference/metacells_metadata.md)
  : Metacells metadata
- [`pseudobulk`](https://verapancaldilab.github.io/multideconv/reference/pseudobulk.md)
  : Pseudobulk
- [`cells_groundtruth`](https://verapancaldilab.github.io/multideconv/reference/cells_groundtruth.md)
  : Cell groundtruth
- [`subgroups`](https://verapancaldilab.github.io/multideconv/reference/subgroups.md)
  : Cell subgroups
- [`sample_labels`](https://verapancaldilab.github.io/multideconv/reference/sample_labels.md)
  : Sample labels
- [`cell_labels`](https://verapancaldilab.github.io/multideconv/reference/cell_labels.md)
  : Cell labels
