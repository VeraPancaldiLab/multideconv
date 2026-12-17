# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working
with code in this repository.

## What This Package Does

**multideconv** is an R package providing an integrative pipeline for
combining multiple cell type deconvolution methods (both first- and
second-generation) from bulk RNA-seq data. It harmonizes outputs across
methods, removes redundant cell types via correlation analysis, and
identifies robust cell subgroups.

## Working Rules

- **Describe a fix and get approval before editing code.** Report the
  bug, the proposed change and how it was verified; apply only after the
  user agrees.
- **Test with small data only.** The dev machine has ~15 GB RAM.
  Subsample (e.g. ~200 cells x 2,000 genes, 4 bulk samples), use 1
  worker/core, cap runs with `timeout`, and run heavy methods one at a
  time. Never compile large packages (e.g. Seurat) from source with many
  cores; use Posit Package Manager binaries into a temporary library
  instead.
- Never write test output into the package tree or the user’s home; run
  in a temp directory
  ([`withr::local_tempdir()`](https://withr.r-lib.org/reference/with_tempfile.html))
  and clean up.

## Development Commands

``` r

devtools::load_all()     # interactive development
devtools::document()     # regenerate man/ + NAMESPACE (required after any roxygen change)
devtools::test()         # testthat suite in tests/testthat/
devtools::check()        # R CMD check
pkgdown::check_pkgdown() # verify _pkgdown.yml before pushing
shiny::runApp('inst/shiny', host='127.0.0.1', port=3838)
```

### CI (GitHub Actions)

- `R-CMD-check.yaml` fails on any **WARNING**. A roxygen block without a
  regenerated `.Rd` (forgetting
  [`devtools::document()`](https://devtools.r-lib.org/reference/document.html))
  produces “Undocumented code objects” and fails CI.
- `pkgdown.yaml` fails if any documented topic is missing from the
  `reference:` index in `_pkgdown.yml`. Every new exported/documented
  function must be added there (sections: Main, Benchmarking, Single
  cell functions, Helpers = exported helpers, Internal = not exported,
  Package Data) or marked `@keywords internal`.
- Exported functions (13): `compute.deconvolution`,
  `compute.deconvolution.analysis`, `aggregate_cell_groups`,
  `extract_cell_type`, `compute_expression_profiles`,
  `compute_profile_pathways`, `replicate_deconvolution_subgroups`,
  `compute.benchmark`, `create_metacells`, `create_sc_pseudobulk`,
  `create_sc_signatures`, `get_cell_type_nomenclature`,
  `standardize_celltype_colnames`. Every other function is tagged
  `@keywords internal` (`.onLoad` uses `@noRd`); new internal functions
  must be too. Every `@param` must be documented, otherwise R CMD check
  warns
  ([`devtools::check_man()`](https://devtools.r-lib.org/reference/check_man.html)
  catches it quickly).
- Non-package files at top level must be listed in `.Rbuildignore`
  (CLAUDE.md, Results, Rplots.pdf, launch_app.R, .vscode, .claude,
  pypath_log, omnipathr-log, …). Do not ignore `vignettes/Results/`: the
  a5 article embeds `vignettes/Results/Benchmark.png` and the a7 article
  the `ML_*.png` figures.

## Installation

``` r

pak::pkg_install("VeraPancaldiLab/multideconv")
```

Several dependencies come from GitHub remotes (omnideconv, immunedeconv,
DWLS, BayesPrism, MOMF, `BisqueRNA=cozygene/bisque`, `bioc/DeconRNASeq`)
— see `DESCRIPTION`. A remote whose repo name differs from the package
name needs the `Package=` prefix, otherwise pak cannot match it.

**Effective minimum R is 4.3.3** (it ships Matrix 1.6-5; current
`SeuratObject` needs Matrix \>= 1.6-4, and current Matrix needs R \>=
4.4). DESCRIPTION keeps `R (>= 4.3)` on purpose: `R (>= 4.3.3)` gives
the `--as-cran` WARNING “Dependence on R version not with patchlevel 0”,
which fails CI. The README/vignette tell R 4.3.0–4.3.2 users to run
`pak::pkg_install("Matrix@1.6-5")` first (verified to resolve on R
4.3.1). `Deriv` (reached via `ggpubr → rstatix → car → pbkrtest → doBy`,
which omnideconv still pulls in) needs R \>= 4.5 in its current version,
so it is pinned to 4.2.0 through `Remotes: Deriv=url::...` and listed in
Imports, because pak only applies a `Remotes` pin to a direct dependency
(unused import → harmless R CMD check NOTE). DeconRNASeq was removed
from Bioconductor 3.22, hence the `bioc/DeconRNASeq` GitHub mirror; it
and DWLS are Suggests although they are default methods. `ggpubr` and
`glmGamPoi` were replaced in code
(`ggtext::element_markdown(angle = 45, ...)`; per-sample sums via a
sparse cells x samples indicator product in
[`create_sc_pseudobulk()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_pseudobulk.md));
do not reintroduce them. `hdWGCNA` is an optional runtime dependency
(`pak::pkg_install("smorabit/hdWGCNA")`) needed only by
[`create_metacells()`](https://verapancaldilab.github.io/multideconv/reference/create_metacells.md);
it is not a `Remote` and is checked via
[`requireNamespace()`](https://rdrr.io/r/base/ns-load.html). `Seurat` is
in Suggests: functions using it
([`create_metacells()`](https://verapancaldilab.github.io/multideconv/reference/create_metacells.md),
[`create_sc_pseudobulk()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_pseudobulk.md))
must check [`requireNamespace("Seurat")`](https://satijalab.org/seurat)
first.

CIBERSORTx requires credentials and Docker (image
`cibersortx/fractions`). AutogeneS runs in omnideconv’s Python conda env
`r-omnideconv` (module `autogenes`).

## Architecture

All functions live in a single file: `R/cell_deconvolution.R` (~3,000
lines). This is intentional.

### Core Pipeline Flow

1.  **[`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md)**
    — TPM-normalizes (`normalized = TRUE` means “normalize the input”),
    runs Quantiseq plus the signature-based methods over every signature
    (bundled + `Results/custom_signatures/`), then standardizes names
    via
    [`compute.deconvolution.preprocessing()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.preprocessing.md).
    Per-method/signature results are cached as
    `Results/deconv_<method>_<sig>_<data id>.rds` while running (crash
    recovery; the data id is a short md5 of the TPM matrix, so a cache
    is only reused for the same input) and deleted at the end. Signature
    names are the file name without `.txt`
    ([`tools::file_path_sans_ext()`](https://rdrr.io/r/tools/fileutils.html))
    everywhere; `Results/` is removed again if it was created only for
    the cache. It stops with a clear error if no method produced output.
    - **CBSX without credentials is skipped with a warning** (it is in
      the default `methods`), not a hard error.
    - `doParallel = TRUE` with `workers = NULL` uses
      `detectCores() - 1`.
2.  **[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)**
    — removes zero-heavy features (`zero_thr`) and features that barely
    vary (`cv_thr`: coefficient of variation sd/mean below 0.1, each
    feature judged on its own so rare cell types are not penalised),
    splits by cell type
    ([`compute.cell.types()`](https://verapancaldilab.github.io/multideconv/reference/compute.cell.types.md)),
    then groups the features of each cell type by complete-linkage
    hierarchical clustering of their correlations
    ([`compute_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/compute_subgroups.md),
    correlations from
    [`corr_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/corr_subgroups.md)):
    features form a subgroup only if every pair correlates \>= `corr`
    (non-significant correlations, p \>= 0.05, count as 0), and each
    subgroup is summarised by the row median of its members. Features
    are sorted by name before clustering, so ties are broken the same
    way and the result does not depend on column order. There is no
    pruning step and no `seed` (`removeCorrelatedFeatures()`,
    `prune_thr` and `seed` were removed). With `batch`, correlations are
    partial correlations (`ppcor`) controlling for batch.
3.  **[`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md)**
    — applies the learned subgroups (median of the member features) to a
    new cohort, one subgroup at a time in composition order, so
    compositions whose members are earlier subgroups (results saved with
    older versions) still work. On the training data it reproduces the
    “Deconvolution matrix” exactly.
4.  **Machine learning** — fold-aware subgroups are built by **pipeML**
    (`pipeML::prepare_multideconv_folds()`), not by multideconv (see
    below).
5.  **Single-cell workflow** —
    [`create_metacells()`](https://verapancaldilab.github.io/multideconv/reference/create_metacells.md)
    →
    [`create_sc_pseudobulk()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_pseudobulk.md)
    /
    [`create_sc_signatures()`](https://verapancaldilab.github.io/multideconv/reference/create_sc_signatures.md)
    → `compute.deconvolution(sc_deconv = TRUE, ...)`, which calls the
    internal
    [`compute_sc_deconvolution_methods()`](https://verapancaldilab.github.io/multideconv/reference/compute_sc_deconvolution_methods.md).

### Method Categories

- **First-generation / signature-based**: Quantiseq (`immunedeconv`,
  TIL10), EpiDISH, DeconRNASeq, DWLS, CIBERSORTx (CBSX, via
  `omnideconv`), MOMF (needs `sc_matrix`). MCP-counter and xCell were
  removed (helpers kept commented out).
- **Second-generation** (internal
  [`compute_sc_deconvolution_methods()`](https://verapancaldilab.github.io/multideconv/reference/compute_sc_deconvolution_methods.md),
  run via `compute.deconvolution(sc_deconv = TRUE)`, through
  `omnideconv`, need a single-cell reference): AutogeneS, BayesPrism,
  Bisque, CPM, MuSiC, SCDC. AutogeneS and CPM are slow even on tiny
  inputs (tens of minutes / \>5 min).

### Method-specific pitfalls

- **Result element names differ per method** and are extracted by name
  (`$proportions`, `$theta`, `$bulk.props`, `$cellTypePredictions`,
  `$Est.prop.weighted`, `$prop.est.mvw`, `$cell.prop`). A wrong name
  silently yields `NULL` and the method disappears from the output.
  BisqueRNA returns `bulk.props` as **cell types x samples**, so it is
  transposed; every method must end up samples x cell types.
- **CIBERSORTx fallback**
  ([`computeCBSX()`](https://verapancaldilab.github.io/multideconv/reference/computeCBSX.md),
  also used by the parallel version): omnideconv defaults
  `input_dir`/`output_dir` to
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html). On some machines
  the container crashes (error code 139,
  `..._Results.txt does not exist`). Only on that error it retries once
  with `~/user_projects/cibersort/{input,output}` (created on demand);
  any other error is re-raised.
- `name_object` / `name_signature` default to `"scRNAseq"` / `"custom"`
  when `NULL`, to avoid `Method__cell` names and `DWLS--scRNAseq.txt`
  files.

### Metacells (Seurat 4 and 5)

[`create_metacells()`](https://verapancaldilab.github.io/multideconv/reference/create_metacells.md)
/
[`process_group()`](https://verapancaldilab.github.io/multideconv/reference/process_group.md)
must work with both Seurat 4 (SeuratObject 4.x, `Assay`) and Seurat 5
(SeuratObject 5.x, `Assay5`, possibly split layers). Verified on Seurat
4.4.0 and 5.5.1. - Read counts from the metacell object’s own assay
(`DefaultAssay(meta)`; hdWGCNA keeps the input’s default assay,
e.g. `SCT`), with `LayerData(layer = "counts")` on SeuratObject \>= 5
and `GetAssayData(slot = "counts")` on 4. The `slot` argument is defunct
in recent SeuratObject 5 and `layer` does not exist in 4. - Group
subsets are built by selecting cell names from the metadata with
[`which()`](https://rdrr.io/r/base/which.html) and calling
`subset(data, cells = cells_use)`. Do **not** use
`subset(subset = samples_ids == patient, ...)`: a metadata column named
e.g. `patient` shadows the loop variable and silently returns empty
groups. [`which()`](https://rdrr.io/r/base/which.html) handles `NA`
labels. - [`subset()`](https://rdrr.io/r/base/subset.html) is base R’s
S3 generic; it dispatches to `SeuratObject`’s `subset.Seurat`.
`Seurat::subset` does not exist — do not write it. - The user’s `future`
plan is saved and restored (`on.exit`), also on error. hdWGCNA’s
`MetacellsByGroups()` needs a `pca` reduction already present in the
input object. - Metacells are built with
`MetacellsByGroups(mode = "sum")` (integer summed counts) and default
`k = 15`, `max_shared = 10`. `max_shared` must stay below `k`: with
`max_shared = k` metacells can overlap completely and you get about one
metacell per cell.

### Cross-validation folds (pipeML)

`prepare_multideconv_folds()` was **removed from multideconv** (user
decision): it lives in pipeML
(`pipeML::prepare_multideconv_folds(cells_extra, corr, corr_type, zero_thr, cv_thr, tunable)`,
built on `pipeML::fold_features()`), given to `custom_features` of
`pipeML::train_models()`. It calls
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
(fit, `batch` = pipeML’s `batch_var`) and
[`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md)
(project), so these two functions must keep their arguments and output.
It was checked to give the same folds, final model and test features as
the old multideconv version. `pipeML::compute_prediction()` takes the
**raw** deconvolution of test samples and replicates the subgroups
itself. Do not reintroduce a fold function here; the a7 article
documents the pipeML workflow.

### Parallel workers

- Workers (`doParallel`) load the **installed** multideconv, not
  `load_all()` code: reinstall (e.g. into a temp library via
  `R CMD INSTALL -l`) before testing parallel code paths.
- Workers attach the package with
  [`library()`](https://rdrr.io/r/base/library.html), which only exposes
  **exported** functions. An internal function called inside a `%dopar%`
  body must be passed with `.export = "<name>"` (as in
  [`computeCBSX_parallel()`](https://verapancaldilab.github.io/multideconv/reference/computeCBSX_parallel.md),
  [`computeDWLS_parallel()`](https://verapancaldilab.github.io/multideconv/reference/computeDWLS_parallel.md),
  [`computeMOMF_parallel()`](https://verapancaldilab.github.io/multideconv/reference/computeMOMF_parallel.md)),
  otherwise workers fail with “could not find function”.

### File Layout

- `R/cell_deconvolution.R` — all function implementations
- `R/data.R` — documentation for built-in datasets
- `R/zzz.R` —
  [`ensure_results_dir()`](https://verapancaldilab.github.io/multideconv/reference/ensure_results_dir.md)
  helper; `.onLoad()` creates `Results/custom_signatures/` **only in
  interactive sessions** (CRAN/R CMD check forbid writing to the working
  directory at load time)
- `inst/shiny/app.R` — Shiny app (creates its own `Results/`)
- `inst/signatures/` — bundled signature matrices (LM22, TIL10,
  CBSX-\*-scRNAseq)
- `data/` — sample datasets
- `tests/testthat/` — test suite (small built-in data, runs in a temp
  dir)
- `vignettes/` — `multideconv.Rmd` plus articles, in this order (titles
  set by the user): `a1_deconvolution` (Cell-type deconvolution),
  `a2_single_cell` (scRNA-seq deconvolution), `a3_subgroups` (Cell type
  subgroup analysis), `a4_expression_profiles` (Cell type expression
  profiles), `a5_signatures` (Cell types signatures: pseudo-bulk,
  signatures, benchmark), `a6_batch_effects` (Handling batch effects),
  `a7_machine_learning` (Machine learning workflows, pipeML). Every
  exported function must be explained in one of them. The a7 figures
  (`vignettes/Results/ML_*.png`) were made offline on `deconv_bulk` with
  the IMvigor210 clinical data (not shipped); its code chunks are
  `eval = FALSE`.

### Output files

Every function that writes into `Results/` must call
[`ensure_results_dir()`](https://verapancaldilab.github.io/multideconv/reference/ensure_results_dir.md)
first; do not assume `.onLoad()` created it.

### Cell Type Nomenclature

Column names follow `method_signature_celltype`, with `_` as the
separator.
[`standardize_celltype_colnames()`](https://verapancaldilab.github.io/multideconv/reference/standardize_celltype_colnames.md)
harmonizes cell names (it only renames the part after the last `_`, so
cell labels in custom signatures must not contain `_`).
[`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md)
is the single source of truth for the vocabulary; other code, including
sister packages like CellTFusion, should call it rather than hardcode a
copy. All cell names in the bundled signatures map to the correct cell
type.

[`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md)
is the only hardcoded list:
[`standardize_celltype_colnames()`](https://verapancaldilab.github.io/multideconv/reference/standardize_celltype_colnames.md)
(block names/order, plus a trailing `"extra"` block) and
[`compute.cell.types()`](https://verapancaldilab.github.io/multideconv/reference/compute.cell.types.md)
(one element per cell type) are both built from it, excluding
`uncharacterized_cell`, which is in the vocabulary only so Quantiseq’s
proportions sum to 1. To add a cell type: add its name to the vocabulary
and a block (search pattern + rename pattern) in
[`standardize_celltype_colnames()`](https://verapancaldilab.github.io/multideconv/reference/standardize_celltype_colnames.md)
— simple ones go in the `other` list there, placed before the final
B-cell step, which renames everything left over. Block order matters:
earlier blocks claim columns first (e.g. pDCs must be split out of the
Dendritic block before the Plasma block runs). `cells_extra` entries
that are already in the vocabulary are ignored.

[`compute.cell.types()`](https://verapancaldilab.github.io/multideconv/reference/compute.cell.types.md)
intentionally matches cell types by **unanchored substring**
(`grep("Plasma", ...)`), so older/non-standard names
(e.g. `T.cells.CD4.memory.activated`, `Plasma.cells` in `deconv_bulk`)
are still recognized. Anchoring the patterns breaks this.

Feature names must survive the analysis unchanged (users may pass names
with `-`, spaces, …): every
[`data.frame()`](https://rdrr.io/r/base/data.frame.html) in the analysis
path
([`compute_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/compute_subgroups.md),
[`corr_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/corr_subgroups.md),
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md),
[`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md))
uses `check.names = FALSE`. A
[`data.frame()`](https://rdrr.io/r/base/data.frame.html) without it
rewrites names, lookups by name then fail and features are silently
dropped or replicated as zeros.

With `batch`,
[`corr_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/corr_subgroups.md)
uses partial correlations (`ppcor`) and applies the same filter as
without batch (p \< 0.05, no `NA`). A factor/character batch is coded as
one indicator column per batch (`model.matrix(~ factor(batch))[, -1]`),
so every batch’s own shift is removed; a numeric batch is used as one
linear covariate. With a single batch,
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
falls back to ordinary correlations.

Subgroup names are `<CellType>_Subgroup.<i>`; there are no iterations
(the old `.Iteration.<k>` suffix was removed). Numbering is
deterministic because features are sorted by name before clustering.

### Cell group aggregation

`aggregate_cell_groups(deconvolution, cell_groups, min_types = 2, verbose = TRUE)`
adds `<method>_<signature>_<group>` = sum of the group’s cell types,
**only within one method-signature combination** (proportions of the
same sample; never across methods). Rules agreed with the user: - Member
features are **kept** (nothing is replaced). - A combination that
already has the group column is skipped, so a group may reuse a
vocabulary name (`Myeloid.cells`) and the function is idempotent. - A
combination needs at least `min_types` (2) members present, otherwise it
is skipped. - It prints one line per combination (summed members /
already has it / skipped), then a reminder of the two things the user
must do afterwards (new group names in `cells_extra`, otherwise
discarded; same aggregation in a new cohort before
[`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md),
otherwise `NA`), and warns about members that are neither in the
vocabulary nor in the data. The user asked for these two points to be
clearly indicated; keep them in the help page, README and a2 vignette. -
New group names (not in the vocabulary) must not contain `_` nor a
vocabulary cell type name (e.g. `Cancer.cells`, `All.B.cells`):
[`compute.cell.types()`](https://verapancaldilab.github.io/multideconv/reference/compute.cell.types.md)
matches by unanchored substring, so such a feature would be counted in
two cell types. This is a
[`stop()`](https://rdrr.io/r/base/stop.html). - Method-signature
combinations are found by stripping a vocabulary cell type from the end
of the column names; `cells_extra` cell types can be group members but
do not define combinations.

It is a **standalone, optional step after
[`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md)**
(user decision): it is not called by, and has no argument in,
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
or
[`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md);
the analysis output stays at 6 elements. Do not wire it into them. Its
output is used like any deconvolution matrix: new group names go in
`cells_extra` of the analysis/benchmark (and of
`pipeML::prepare_multideconv_folds()`), and a new cohort must be
aggregated with the same groups before
[`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md).

### Extracting a cell type

`extract_cell_type(deconvolution, cell_type, cells_extra = NULL, plot = FALSE, file_name = NULL, width = 8, height = 6)`
returns the columns of **one** cell type from a raw deconvolution
matrix, a subgrouped one, or the whole output list of
[`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
(uses “Deconvolution matrix”). Unlike
[`compute.cell.types()`](https://verapancaldilab.github.io/multideconv/reference/compute.cell.types.md),
matching is **exact**: a raw feature must end in `_<cell type>`, a
subgroup must be `<cell type>_Subgroup.<i>`, so `B.cells` does not
return `B.naive.cells`, and `uncharacterized_cell` (which contains `_`)
works. The cell type must be in
`get_cell_type_nomenclature(cells_extra)`
([`stop()`](https://rdrr.io/r/base/stop.html) otherwise); no features
found gives a warning and a 0-column data frame. Columns: subgroups by
number (`Subgroup.2` before `Subgroup.12`), then single method-signature
features by name. `plot = TRUE` prints a vertical bar plot (one bar per
feature, x labels at 90 degrees so long names are not cut, mean +/- SE
across samples, one colour, cell type as title; no colouring by feature
type and no grouping by a trait, by user decision), saves
`Results/Cell_type_features_<file_name>.pdf` only if `file_name` is
given, and stores the ggplot in `attr(result, "plot")`; the return value
is always the data frame.

### Expression profiles

`compute_expression_profiles(expression, deconvolution, subgroups = NULL, cells_extra = NULL, verbose = TRUE)`
returns a **genes x features** matrix: the expression of each gene in
each deconvolution feature (adapted from CellTBool’s
`estimate_expression_profiles_subgroups()`, without its
two-group/permutation part, by user decision). Features are grouped into
method-signature combinations by stripping a vocabulary cell type from
the end of the name (else the last `_` field), so two-part names such as
`Quantiseq_Macrophages.M2` work. Within each combination, each gene’s
bulk expression across samples is regressed on the combination’s
proportions with
[`nnls::nnls()`](https://rdrr.io/pkg/nnls/man/nnls.html) (one profile
per cell type for the whole cohort, not per sample; genes never
expressed get 0; samples with NA proportions are dropped for that
combination). With `subgroups`, output columns = the subgroups
“Deconvolution matrix” columns: subgroup = gene-wise
[`matrixStats::rowMedians()`](https://rdrr.io/pkg/matrixStats/man/rowMedians.html)
of its members’ profiles (members that are earlier subgroups are
expanded), ungrouped features keep their own; members missing from
`deconvolution` are a [`stop()`](https://rdrr.io/r/base/stop.html).
Checks: samples matched by name
([`stop()`](https://rdrr.io/r/base/stop.html) if \< 2 in common),
negative expression is a [`stop()`](https://rdrr.io/r/base/stop.html),
max \< 50 warns (looks log-transformed), a combination with samples \<=
cell types warns (non-unique fit). `nnls` is in Suggests (checked with
[`requireNamespace()`](https://rdrr.io/r/base/ns-load.html)). ~15 s for
12,675 genes x 30 samples x 37 combinations. Its output has features as
columns, so `extract_cell_type(profiles, "<cell type>")` selects one
cell type’s profiles.

### Pathway activities of expression profiles

`compute_profile_pathways(profiles, features = NULL, network = NULL, source = "source", target = "target", weight = "weight", minsize = 5, log = TRUE, pval = 0.05, plot = TRUE, file_name = NULL, width = 8, height = 5)`
scores each profile column (genes x profiles, e.g. from
[`compute_expression_profiles()`](https://verapancaldilab.github.io/multideconv/reference/compute_expression_profiles.md))
as one sample with
[`decoupleR::run_ulm()`](https://saezlab.github.io/decoupleR/reference/run_ulm.html)
(decoupleR in Suggests). `network = NULL` downloads human PROGENy top
500 with
[`decoupleR::get_progeny()`](https://saezlab.github.io/decoupleR/reference/get_progeny.html)
(needs OmnipathR + internet; the vignette passes the local
`vignettes/Results/Pathways_collection_PROGENy.csv` instead). Profiles
are log2(x + 1) first unless `log = FALSE` (negative values with
`log = TRUE` are a [`stop()`](https://rdrr.io/r/base/stop.html));
constant profiles are dropped with a warning. Returns a long data frame
`Feature, Pathway, Score, p_value, p_adj` (BH within each profile).
Plot: one facet per profile (`facet_wrap(nrow = 1)`), pathways ordered
by mean score across profiles, \* for `p_adj < pval`; saved as
`Results/Profile_pathways_<file_name>.pdf` only with `file_name`; ggplot
in `attr(result, "plot")`.

`compute.subgroup.pathways()` was **removed** (with its `WGCNA`
dependency); there are no deprecated functions in the package or the
reference index. The Shiny app’s “Profiles & Pathways” tab uses
[`compute_expression_profiles()`](https://verapancaldilab.github.io/multideconv/reference/compute_expression_profiles.md)
(raw deconvolution + subgroups from the Analysis tab), optionally
[`extract_cell_type()`](https://verapancaldilab.github.io/multideconv/reference/extract_cell_type.md),
then
[`compute_profile_pathways()`](https://verapancaldilab.github.io/multideconv/reference/compute_profile_pathways.md).

### Custom Signatures

Users can add `.txt` signature files to `Results/custom_signatures/`;
[`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md)
picks them up automatically (use `signatures_select` to restrict).

### Parallel Execution

`doParallel`/`foreach` for method-level parallelism and
`future`/`future.apply` for metacells. When debugging, set
`future::plan(future::sequential)`.

## Testing

`tests/testthat/` (testthat edition 3, `withr` in Suggests) covers
nomenclature, preprocessing, analysis + replication, cell group
aggregation (standalone, and its output through the analysis and
replication), subgroup grouping (every pair in a subgroup \>= `corr`,
same result for any column order; same-method features are grouped like
any others), replication (including subgroups built from earlier
subgroups), benchmark and CBSX skipping. Tests use the built-in datasets
(`deconvolution`, `cells_groundtruth`, `raw_counts`) and run in a
temporary directory;
[`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md)
tests are `skip_on_cran()`.
