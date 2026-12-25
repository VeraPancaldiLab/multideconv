# Pathway activities of expression profiles

Scores pathway activities in expression profiles, such as those of
[`compute_expression_profiles()`](https://verapancaldilab.github.io/multideconv/reference/compute_expression_profiles.md),
with the univariate linear model (ULM) of decoupleR, by default with the
PROGENy pathways, and plots them.

## Usage

``` r
compute_profile_pathways(
  profiles,
  features = NULL,
  network = NULL,
  source = "source",
  target = "target",
  weight = "weight",
  minsize = 5,
  log = TRUE,
  pval = 0.05,
  plot = TRUE,
  file_name = NULL,
  width = 8,
  height = 5
)
```

## Arguments

- profiles:

  Matrix with genes as rows and profiles as columns, on a linear scale
  (e.g. the output of
  [`compute_expression_profiles()`](https://verapancaldilab.github.io/multideconv/reference/compute_expression_profiles.md),
  or of
  [`extract_cell_type()`](https://verapancaldilab.github.io/multideconv/reference/extract_cell_type.md)
  on it).

- features:

  Optional character vector with the columns of `profiles` to score.
  Default: all columns.

- network:

  Data frame with the pathway network: one row per pathway-gene pair,
  with the pathway, the gene and the weight of the gene (columns named
  in `source`, `target` and `weight`). If `NULL` (default), the human
  PROGENy network with the top 500 genes per pathway is downloaded with
  [`decoupleR::get_progeny()`](https://saezlab.github.io/decoupleR/reference/get_progeny.html)
  (needs the OmnipathR package and an internet connection).

- source, target, weight:

  Names of the pathway, gene and weight columns of `network`.

- minsize:

  Minimum number of genes of a pathway present in the profiles for the
  pathway to be scored.

- log:

  Boolean value to whether log2(x + 1)-transform the profiles before
  scoring (set `FALSE` if they are already log-transformed).

- pval:

  Adjusted p-value threshold used to mark the pathways in the plot.

- plot:

  Boolean value to whether draw a bar plot of the scores, one panel per
  profile (pathways ordered by their mean score; \* adjusted p-value \<
  `pval`).

- file_name:

  A string; if given (and `plot = TRUE`), the plot is saved as
  `Results/Profile_pathways_<file_name>.pdf`.

- width, height:

  Plot width and height in inches, used when the plot is saved.

## Value

A data frame with one row per profile and pathway: `Feature`, `Pathway`,
`Score` (ULM t-value), `p_value` and `p_adj` (Benjamini-Hochberg within
each profile). With `plot = TRUE` the ggplot object is printed and kept
in the attribute `"plot"` (`attr(result, "plot")`).

## Details

Each profile is scored as one expression sample: for each pathway, ULM
regresses the profile on the weights of the pathway's responsive genes
(genes outside the pathway weigh 0), and the score is the t-value of the
slope (\> 0: the profile is higher in the genes that go up with the
pathway). P-values are adjusted with Benjamini-Hochberg across the
pathways of each profile. Profiles are log2(x + 1)-transformed first
(`log = TRUE`), as expression-based scores are computed on
log-transformed expression.

## Examples

``` r
# \donttest{
data("raw_counts")
data("deconv_bulk")

tpm = ADImpute::NormalizeTPM(raw_counts, log = FALSE)
#> Converting input to matrix.
deconv = deconv_bulk[colnames(tpm), ]
subgroups = compute.deconvolution.analysis(deconv, corr = 0.7)
profiles = compute_expression_profiles(tpm, deconv, subgroups = subgroups)
#> Expression profiles: 30 samples, 12675 genes, 37 method-signature combinations

# PROGENy activities of two M2 macrophage subgroups (network downloaded with decoupleR::get_progeny())
m2 = extract_cell_type(profiles, "Macrophages.M2")
if (requireNamespace("decoupleR", quietly = TRUE) && requireNamespace("OmnipathR", quietly = TRUE)) {
  pathways = compute_profile_pathways(m2, features = colnames(m2)[1:2])
}
#> Warning: 'OmnipathR::get_annotation_resources' is deprecated.
#> Use 'annotation_resources' instead.
#> See help("Deprecated")
#> Warning: URL 'https://ftp.expasy.org/databases/uniprot/current_release/knowledgebase/complete/docs/speclist.txt': Timeout of 60 seconds was reached
#> Warning: URL 'https://ftp.expasy.org/databases/uniprot/current_release/knowledgebase/complete/docs/speclist.txt': Timeout of 60 seconds was reached
#> Warning: URL 'https://ftp.expasy.org/databases/uniprot/current_release/knowledgebase/complete/docs/speclist.txt': Timeout of 60 seconds was reached
#> Warning: Failed to load organism names by `uniprot_organisms`, the names from this resource will be missing. Reason: cannot open the connection to 'https://ftp.expasy.org/databases/uniprot/current_release/knowledgebase/complete/docs/speclist.txt'
#> Warning: 'OmnipathR::import_omnipath_annotations' is deprecated.
#> Use 'annotations' instead.
#> See help("Deprecated")

# }
```
