# Extract the features of a cell type

Returns the columns of a deconvolution matrix that estimate one cell
type, using the multideconv nomenclature
([`get_cell_type_nomenclature()`](https://verapancaldilab.github.io/multideconv/reference/get_cell_type_nomenclature.md)).
It works on the raw deconvolution and on the subgrouped one:

## Usage

``` r
extract_cell_type(
  deconvolution,
  cell_type,
  cells_extra = NULL,
  plot = FALSE,
  file_name = NULL,
  width = 8,
  height = 6
)
```

## Arguments

- deconvolution:

  A deconvolution matrix (samples as rows, features as columns): the
  output of
  [`compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.md),
  [`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md)
  or
  [`replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.md),
  or the "Deconvolution matrix" of
  [`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md).
  The whole output list of
  [`compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.md)
  is also accepted (its "Deconvolution matrix" is used).

- cell_type:

  A cell type name of the nomenclature (e.g. `"Macrophages.M2"`).

- cells_extra:

  Character vector of cell type names that are not in the nomenclature
  (e.g. custom signature cell types or groups made with
  [`aggregate_cell_groups()`](https://verapancaldilab.github.io/multideconv/reference/aggregate_cell_groups.md))
  and can be given in `cell_type`.

- plot:

  Boolean value to whether draw a bar plot of the extracted features:
  one bar per feature with its mean value across samples (error bars:
  standard error).

- file_name:

  A string; if given (and `plot = TRUE`), the plot is saved as
  `Results/Cell_type_features_<file_name>.pdf`.

- width, height:

  Plot width and height in inches, used when the plot is saved.

## Value

A data frame with the samples as rows and only the features of the cell
type as columns: the subgroups (by number) and then the single
method-signature features (by name). With `plot = TRUE` the ggplot
object is printed and kept in the attribute `"plot"`
(`attr(result, "plot")`).

## Details

- Raw features (`<method>_<signature>_<cell type>`, e.g.
  `CBSX_LM22_Macrophages.M2`): the name ends in `_<cell type>`.

- Subgroups (`<cell type>_Subgroup.<i>`, e.g.
  `Macrophages.M2_Subgroup.1`): the cell type is the part before
  `_Subgroup.<i>`.

The cell type is matched exactly, so `"B.cells"` does not return
`B.naive.cells` or `B.memory.cells`.

## Examples

``` r

data("deconvolution")

# Raw deconvolution: every method-signature estimate of M2 macrophages
m2 = extract_cell_type(deconvolution, cell_type = "Macrophages.M2")
colnames(m2)
#>  [1] "CBSX_BPRNACan3DProMet_Macrophages.M2"       
#>  [2] "CBSX_BPRNACanProMet_Macrophages.M2"         
#>  [3] "CBSX_BPRNACan_Macrophages.M2"               
#>  [4] "CBSX_CCLE.TIL10_Macrophages.M2"             
#>  [5] "CBSX_LM22_Macrophages.M2"                   
#>  [6] "CBSX_TIL10_Macrophages.M2"                  
#>  [7] "DWLS_BPRNACan3DProMet_Macrophages.M2"       
#>  [8] "DWLS_BPRNACanProMet_Macrophages.M2"         
#>  [9] "DWLS_BPRNACan_Macrophages.M2"               
#> [10] "DWLS_CCLE.TIL10_Macrophages.M2"             
#> [11] "DWLS_LM22_Macrophages.M2"                   
#> [12] "DWLS_TIL10_Macrophages.M2"                  
#> [13] "DeconRNASeq_BPRNACan3DProMet_Macrophages.M2"
#> [14] "DeconRNASeq_BPRNACanProMet_Macrophages.M2"  
#> [15] "DeconRNASeq_BPRNACan_Macrophages.M2"        
#> [16] "DeconRNASeq_CCLE.TIL10_Macrophages.M2"      
#> [17] "DeconRNASeq_LM22_Macrophages.M2"            
#> [18] "DeconRNASeq_TIL10_Macrophages.M2"           
#> [19] "Epidish_BPRNACan3DProMet_Macrophages.M2"    
#> [20] "Epidish_BPRNACanProMet_Macrophages.M2"      
#> [21] "Epidish_BPRNACan_Macrophages.M2"            
#> [22] "Epidish_CCLE.TIL10_Macrophages.M2"          
#> [23] "Epidish_LM22_Macrophages.M2"                
#> [24] "Epidish_TIL10_Macrophages.M2"               
#> [25] "Quantiseq_Macrophages.M2"                   

# Subgroups: the M2 macrophage subgroups and the M2 features that joined no subgroup
subgroups = compute.deconvolution.analysis(deconvolution, corr = 0.7)
m2_subgroups = extract_cell_type(subgroups, cell_type = "Macrophages.M2", plot = TRUE)

```
